#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fmi2Functions.h"
#include "model.h"
#include "evaluate.h"
#include "simulation.h"

/* Relative tolerance for comparing points in time */
#define TIME_TOLERANCE 1e-9

/* A clock difference below this fraction of the communication step size is rounding
   and passes silently; a larger one (still within TIME_TOLERANCE) is reported */
#define CLOCK_WARNING_FRACTION 1e-6

/* Buffer size for formatted log messages (a message of the model, which may
   name a file by its full path, plus a prefix) */
#define LOG_BUFFER_SIZE (MODEL_MESSAGE_SIZE + 256)

/* Marks a block of memory as an FMU state of this template, in the layout
   of fmuSnapshot ("FMS4"). Changed with the layout, so that the serialized
   state of an older build, which may have the same size, is refused
   (layout 1, "FMUS": the model data were a flexible array member;
   layout 2, "FMS2": no layoutHash; layout 3, "FMS3": no input derivatives) */
#define SNAPSHOT_MAGIC 0x464D5334u

/***************************************************
 * Type Definitions and Enums
 ***************************************************/

/**
 * FMU instance structure (myFMU2)
 *
 * Wraps the model-agnostic modelInstance with FMI-specific
 * metadata, callbacks, and state tracking.
 */
typedef struct {
    /* Metadata */
    char* instanceName;

    /* Experiment time bounds (the current time is model->time) */
    fmi2Real    startTime;
    fmi2Real    stopTime;
    fmi2Boolean stopTimeDefined;

    /* The enabled log categories (bits of logCategory): logStatusError from
       fmi2Instantiate on, the others as loggingOn says; fmi2SetDebugLogging
       switches each of them */
    unsigned int logLevel;

    /* FMU state machine tracking */
    unsigned int state;

    /* Outputs must be recomputed before they are read */
    fmi2Boolean outputsAreStale;

    /* modelDataLayoutHash() of the model, written into every snapshot */
    uint32_t layoutHash;

    /* The first time derivatives of the Real inputs for the next step, set
       by fmi2SetRealInputDerivatives: an Inputs block [sizeOfInputs bytes]
       with each derivative at the offset of its input, 0 for the other
       fields. Part of the FMU state. NULL for a model without inputs */
    void* inputDerivatives;

    /* Work memory of a step that interpolates the inputs: the inputs at the
       communication point, as the integration tool set them [sizeOfInputs
       bytes], and the time of that point */
    void*    inputsAtCommunicationPoint;
    fmi2Real communicationPoint;

    /* Integration tool callbacks */
    fmi2CallbackLogger       logger;
    fmi2ComponentEnvironment componentEnvironment;

    /* Model instance (FMU-agnostic) */
    modelInstance* model;
} myFMU2;

/**
 * Log category enumeration
 *
 * Bitmask-based log levels. Multiple categories can be enabled
 * simultaneously via bitwise OR.
 */
typedef enum {
    logNone          = 0,
    logEvents        = 1 << 0,  /* Lifecycle of the FMU (instantiated, initialized, ...) */
    logStatusWarning = 1 << 1,  /* A function returned fmi2Warning or fmi2Discard */
    logStatusError   = 1 << 2,  /* A function returned fmi2Error */
    logFmi2Call      = 1 << 3,  /* Successful calls of frequently used functions */
    logStatistics    = 1 << 4,  /* The cost of every fmi2DoStep, and in total at fmi2Terminate */
    logAll           = (1 << 5) - 1
} logCategory;

/**
 * Names of the log categories
 *
 * Single place that maps category names to bits. The same names must be
 * listed as LogCategories in the modelDescription.xml
 * (see fmi2ModelDescription.c).
 */
static const struct {
    const char*  name;
    unsigned int mask;
} LOG_CATEGORIES[] = {
    { "logAll",           logAll },
    { "logEvents",        logEvents },
    { "logStatusWarning", logStatusWarning },
    { "logStatusError",   logStatusError },
    { "logFmi2Call",      logFmi2Call },
    { "logStatistics",    logStatistics },
};

#define NUMBER_OF_LOG_CATEGORIES (sizeof(LOG_CATEGORIES) / sizeof(LOG_CATEGORIES[0]))

/**
 * FMU state machine enumeration
 *
 * The FMU is in exactly one of these states. They are bits so that the set
 * of states a function may be called in can be written as a bitmask.
 * Follows FMI 2.0 state machine specification for co-simulation.
 */
typedef enum {
    stateStartEnd           = 0,       /* Pseudo-state (not tracked) */
    stateInstantiated       = 1 << 0,  /* Set by fmi2Instantiate and fmi2Reset */
    stateInitializationMode = 1 << 1,  /* Set by fmi2EnterInitializationMode */
    stateStepComplete       = 1 << 2,  /* Set by fmi2ExitInitializationMode and fmi2DoStep */
    stateStepInProgress     = 1 << 3,  /* Asynchronous fmi2DoStep (not used) */
    stateStepFailed         = 1 << 4,  /* fmi2DoStep returned fmi2Discard */
    stateStepCanceled       = 1 << 5,  /* Set by fmi2CancelStep (not used) */
    stateTerminated         = 1 << 6,  /* Set by fmi2Terminate */
    stateError              = 1 << 7,  /* A function returned fmi2Error */
} stateCategory;

/**
 * Snapshot of an FMU instance (fmi2FMUstate)
 *
 * Holds everything that changes during a simulation. Instance name,
 * callbacks and log level belong to the instance and are not part of it.
 * A snapshot is one block of memory: this header, directly followed by the
 * model data (saveModelData(), modelDataSize() bytes at snapshot + 1), then
 * by the input derivatives (myFMU2.inputDerivatives, sizeOfInputs bytes).
 * It contains no pointers, so its bytes are also the serialized form of the
 * FMU state. The current time and the model's unpublished internals are
 * part of the model data.
 *
 * The model data are not a flexible array member of the struct: the header
 * is also used on its own (to check serialized bytes before they are
 * accepted), and an object of a struct with a flexible array member has no
 * room for its elements, which MSVC warns about (C4815).
 */
typedef struct {
    uint32_t      magic;       /* SNAPSHOT_MAGIC */
    uint32_t      guidHash;    /* Identifies the model the snapshot was taken from */
    uint32_t      layoutHash;  /* The layout of its model data (modelDataLayoutHash()), so that the
                                  serialized state of a build of the model whose variables moved is
                                  refused, also if its size and GUID are the same */
    fmi2Real      startTime;
    fmi2Real      stopTime;
    fmi2Boolean   stopTimeDefined;
    fmi2Boolean   outputsAreStale;
    unsigned int  state;
} fmuSnapshot;

/***************************************************
 * FMI2 Function State Validation Bitmasks
 *
 * These macros define which FMU states are valid
 * for calling each FMI function. Used for runtime
 * state machine validation.
 *
 * Once a function has returned fmi2Error the FMU is in stateError. From
 * there it can only be reset, freed or set back to a snapshot; reading
 * variables, taking a snapshot and changing the logging stay possible for
 * diagnosis.
 ***************************************************/

#define STATE_anyButError (stateInstantiated | stateInitializationMode | stateStepComplete | \
                           stateStepInProgress | stateStepFailed | stateStepCanceled | stateTerminated)
#define STATE_any         (STATE_anyButError | stateError)

#define STATE_fmi2SetupExperiment (stateInstantiated)
#define STATE_fmi2SetDebugLogging (STATE_any)
#define STATE_fmi2EnterInitializationMode (stateInstantiated)
#define STATE_fmi2ExitInitializationMode (stateInitializationMode)
#define STATE_fmi2SetReal (stateInstantiated | stateInitializationMode | stateStepComplete)
/* "Restrictions on using the function are the same as for the fmi2SetReal
 * function" (FMI 2.0.5, section 4.2.1) */
#define STATE_fmi2SetRealInputDerivatives STATE_fmi2SetReal
#define STATE_fmi2GetReal (stateInstantiated | stateInitializationMode | stateStepComplete | \
                           stateStepFailed | stateStepCanceled | stateTerminated | stateError)
/* Integer, Boolean and String variables follow the same rules as Real variables */
#define STATE_fmi2SetInteger STATE_fmi2SetReal
#define STATE_fmi2SetBoolean STATE_fmi2SetReal
#define STATE_fmi2SetString  STATE_fmi2SetReal
#define STATE_fmi2GetInteger STATE_fmi2GetReal
#define STATE_fmi2GetBoolean STATE_fmi2GetReal
#define STATE_fmi2GetString  STATE_fmi2GetReal
/* Fixed parameters and states may only be set before the simulation starts */
#define STATE_setBeforeSimulation (stateInstantiated | stateInitializationMode)
/* A state with initial="approx" may only be set before the initialization
 * (FMI 2.0.5, section 4.2.4, state machine table: in Initialization Mode only
 * variables with initial="exact" and inputs can be set) */
#define STATE_setBeforeInitialization (stateInstantiated)
#define STATE_fmi2DoStep (stateStepComplete)
#define STATE_fmi2Terminate (stateStepComplete | stateStepFailed)
#define STATE_fmi2Reset (STATE_any)
#define STATE_fmi2GetStatus (stateStepComplete | stateStepInProgress | stateStepFailed | stateTerminated)
/* A snapshot can be taken in every state (FMI 2.0.5, section 4.2.4, state
 * machine table); in the error state "always, but retrieved values are
 * usable for debugging only" (footnote 7). A snapshot taken before an error
 * can be restored to recover from it */
#define STATE_fmi2GetFMUstate (STATE_any)
#define STATE_fmi2SetFMUstate (STATE_any)
#define STATE_fmi2FreeFMUstate (STATE_any)
#define STATE_fmi2SerializeFMUstate (STATE_any)
/* The states of the getters but instantiated, where the model is not
 * initialized (FMI 2.0.5, section 4.2.4, state machine table) */
#define STATE_fmi2GetDirectionalDerivative (stateInitializationMode | stateStepComplete | stateStepFailed | \
                                            stateStepCanceled | stateTerminated | stateError)
/* The states of the getters but instantiated and Initialization Mode: the
 * derivatives belong to the simulation (FMI 2.0.5, section 4.2.4, state
 * machine table) */
#define STATE_fmi2GetRealOutputDerivatives (stateStepComplete | stateStepFailed | stateStepCanceled | \
                                            stateTerminated | stateError)

/***************************************************
 * Helper Functions
 ***************************************************/

/**
 * Name of a log category as listed in the modelDescription.xml
 */
static const char* logCategoryName(logCategory category)
{
    for (size_t k = 0; k < NUMBER_OF_LOG_CATEGORIES; k++) {
        if (LOG_CATEGORIES[k].mask == (unsigned int)category) {
            return LOG_CATEGORIES[k].name;
        }
    }
    return "logAll";
}

/**
 * Core logging function (variadic message support)
 *
 * Formats message with vsnprintf and forwards to integration tool's logger.
 *
 * Implementation notes:
 * - The logger of the integration tool is itself printf-like. The formatted
 *   text is therefore passed as argument of "%s" and never as the format,
 *   otherwise a '%' in the text (e.g. in a variable name) would be
 *   interpreted a second time
 * - Messages longer than LOG_BUFFER_SIZE are truncated
 */
static void logMessage(
    const myFMU2* fmu,
    logCategory category,
    fmi2Status status,
    const char* message,
    va_list args)
{
    if (fmu->logLevel & category) {
        char buffer[LOG_BUFFER_SIZE];
        vsnprintf(buffer, sizeof(buffer), message, args);
        fmu->logger(
            fmu->componentEnvironment,
            fmu->instanceName,
            status,
            logCategoryName(category),
            "%s",
            buffer
        );
    }
}

/**
 * Log an event in the lifecycle of the FMU
 */
static void logEventMessage(const myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logEvents, fmi2OK, message, args);
    va_end(args);
}

/**
 * Log a successful call of a frequently used function
 */
static void logCallMessage(const myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logFmi2Call, fmi2OK, message, args);
    va_end(args);
}

/**
 * Log the cost of the simulation
 */
static void logStatisticsMessage(const myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logStatistics, fmi2OK, message, args);
    va_end(args);
}

/**
 * Log a set of counts of the work (see modelStatistics in model.h) as
 * "what: name=value ...", every counter by the name of its field in the
 * order of the struct, so that a master can parse the line
 *
 * Implementation notes:
 * - %llu with a cast: uint64_t is unsigned long on some platforms and
 *   unsigned long long on others, and %llu is understood by every compiler
 *   csfmu supports (PRIu64 needs <inttypes.h> for one format)
 */
static void logCounts(const myFMU2* fmu, const char* what, const modelCounts* counts)
{
    logStatisticsMessage(fmu,
                         "%s: derivatives=%llu jacobians=%llu decompositions=%llu steps=%llu rejectedSteps=%llu "
                         "newtonIterations=%llu locationTrials=%llu residuals=%llu algebraicIterations=%llu "
                         "algebraicJacobians=%llu dampedTrials=%llu",
                         what,
                         (unsigned long long)counts->derivatives,
                         (unsigned long long)counts->jacobians,
                         (unsigned long long)counts->decompositions,
                         (unsigned long long)counts->steps,
                         (unsigned long long)counts->rejectedSteps,
                         (unsigned long long)counts->newtonIterations,
                         (unsigned long long)counts->locationTrials,
                         (unsigned long long)counts->residuals,
                         (unsigned long long)counts->algebraicIterations,
                         (unsigned long long)counts->algebraicJacobians,
                         (unsigned long long)counts->dampedTrials);
}

/**
 * Log a warning message
 */
static void logWarningMessage(const myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logStatusWarning, fmi2Warning, message, args);
    va_end(args);
}

/**
 * Log an error and put the FMU into the error state
 *
 * Always returns fmi2Error, so that a function can fail with
 * "return enterErrorState(fmu, ...)".
 */
static fmi2Status enterErrorState(myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logStatusError, fmi2Error, message, args);
    va_end(args);

    fmu->state = stateError;
    return fmi2Error;
}

/**
 * Log why a step was discarded and put the FMU into the step failed state
 *
 * Always returns fmi2Discard, so that fmi2DoStep can fail with
 * "return discardStep(fmu, ...)". The caller must have rolled the model
 * back to the communication point before.
 */
static fmi2Status discardStep(myFMU2* fmu, const char* message, ...)
{
    va_list args;
    va_start(args, message);
    logMessage(fmu, logStatusWarning, fmi2Discard, message, args);
    va_end(args);

    fmu->state = stateStepFailed;
    return fmi2Discard;
}

/**
 * Common checks at the start of every FMI function
 *
 * Returns the FMU instance, or NULL if the component is NULL or the
 * function may not be called in the current state. In the latter case the
 * error is logged and the FMU enters the error state.
 */
static myFMU2* enterFunction(fmi2Component c, unsigned int allowedStates, const char* functionName)
{
    myFMU2* fmu = (myFMU2*)c;

    if (!fmu) {
        return NULL;
    }

    if (!(fmu->state & allowedStates)) {
        enterErrorState(fmu, "Illegal call sequence for %s.", functionName);
        return NULL;
    }

    return fmu;
}

/**
 * Fail a function that belongs to a capability the FMU does not have
 *
 * The capability flags in the modelDescription.xml tell the integration
 * tool not to call these functions, so calling them is an error (and not a
 * warning, which would mean that the call had an effect).
 */
static fmi2Status notSupported(fmi2Component c, const char* functionName)
{
    myFMU2* fmu = (myFMU2*)c;

    if (!fmu) {
        return fmi2Error;
    }

    return enterErrorState(fmu, "%s is not supported.", functionName);
}

/**
 * Tolerance for comparing a point in time with the given one
 */
static fmi2Real timeTolerance(fmi2Real time)
{
    return TIME_TOLERANCE * fmax(1.0, fabs(time));
}

/**
 * Initialize the model for the current values of its variables
 *
 * Runs initializeModel(), which starts from the same initial guesses every
 * time (see beginInitialization()), and checks that the states and the Real
 * discrete states are finite.
 * If the model cannot start, the FMU enters the error state with the model's
 * reason and returns fmi2Error. A numerical failure (SIM_DISCARD) is an
 * error too: neither fmi2ExitInitializationMode nor a getter may return
 * fmi2Discard in Co-Simulation (FMI 2.0.5, section 2.1.3). The model keeps the
 * values the initialization left; the outputs are marked stale, so that
 * values read in the error state match the other variables.
 */
static fmi2Status initializeForCurrentValues(myFMU2* fmu)
{
    modelInstance* model = fmu->model;

    model->message[0] = '\0';
    if (initializeModel(model) != SIM_OK) {
        fmu->outputsAreStale = fmi2True;
        return enterErrorState(fmu, "Initialization failed: %s",
                               model->message[0] != '\0' ? model->message
                                                         : "the model's initialize function reported an error.");
    }

    size_t failed = modelFirstNonFiniteState(model);
    if (failed < model->def->numberOfStates) {
        fmu->outputsAreStale = fmi2True;
        return enterErrorState(fmu, "Initialization failed: state '%s' is not finite.",
                               modelStateName(model->def, failed));
    }

    failed = modelFirstNonFiniteDiscreteState(model);
    if (failed < model->def->numberOfVariables) {
        fmu->outputsAreStale = fmi2True;
        return enterErrorState(fmu, "Initialization failed: discrete state '%s' is not finite.",
                               model->def->variables[failed].name);
    }

    return fmi2OK;
}

/**
 * Recompute the calculated parameters, the outputs and the local variables
 * if a variable was set since they were computed (the output equation
 * computes the outputs and the locals, and may use the calculated parameters)
 *
 * In Initialization Mode the model is initialized for the current values
 * first, so that what the master reads there is what the simulation starts
 * from (FMI 2.0.5, section 4.2.4, Initialization Mode: "In this state,
 * equations are active to determine all outputs"). Every initialization
 * starts from the same guesses, so it only depends on the current values,
 * however often the master sets and reads.
 *
 * The algebraic equations of a model are solved before the outputs are
 * computed (evaluateOutputs()), except in the instantiated state: the model
 * is not initialized there, and its algebraic variables hold their guesses
 * (their start values or the values the master set), like the states with
 * initial="approx".
 *
 * Returns fmi2Error if that initialization or the solution of the algebraic
 * equations fails (the FMU is then in the error state, with the reason in
 * the log), fmi2OK otherwise.
 */
static fmi2Status refreshOutputs(myFMU2* fmu)
{
    if (!fmu->outputsAreStale) {
        return fmi2OK;
    }

    modelInstance* model = fmu->model;

    if (fmu->state == stateInitializationMode) {
        if (initializeForCurrentValues(fmu) != fmi2OK) {
            return fmi2Error;
        }
    } else {
        computeCalculatedParameters(model);
    }

    if (fmu->state == stateInstantiated) {
        model->getOutputs(model);
    } else {
        model->message[0] = '\0';
        if (evaluateOutputs(model) != SIM_OK) {
            return enterErrorState(fmu, "The outputs could not be computed: %s", model->message);
        }
    }
    fmu->outputsAreStale = fmi2False;
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Inquiry Functions
 ***************************************************/

/**
 * Returns the platform identifier from fmi2TypesPlatform.h
 */
const char* fmi2GetTypesPlatform(void)
{
    return fmi2TypesPlatform;
}

/**
 * Returns the FMI version from fmi2Functions.h
 */
const char* fmi2GetVersion(void)
{
    return fmi2Version;
}

/***************************************************
 * FMI 2.0 Creation and Destruction
 ***************************************************/

/**
 * Report why fmi2Instantiate failed
 *
 * There is no instance yet, so the logger of the integration tool is called
 * directly and independent of loggingOn. The message is formatted like
 * printf and passed as argument of "%s", as in logMessage()
 */
static fmi2Component instantiationFailed(const fmi2CallbackFunctions* functions, fmi2String instanceName,
                                         const char* format, ...)
{
    char message[LOG_BUFFER_SIZE];
    va_list args;
    va_start(args, format);
    vsnprintf(message, sizeof(message), format, args);
    va_end(args);

    functions->logger(functions->componentEnvironment, instanceName ? instanceName : "",
                      fmi2Error, logCategoryName(logStatusError), "%s", message);
    return NULL;
}

/**
 * Value of a hexadecimal digit, or -1 if c is none
 */
static int hexDigitValue(char c)
{
    if (c >= '0' && c <= '9') {
        return c - '0';
    }
    if (c >= 'a' && c <= 'f') {
        return c - 'a' + 10;
    }
    if (c >= 'A' && c <= 'F') {
        return c - 'A' + 10;
    }
    return -1;
}

/**
 * Whether text starts with prefix, ignoring the case of ASCII letters
 */
static fmi2Boolean startsWithIgnoringCase(const char* text, const char* prefix)
{
    for (; *prefix != '\0'; text++, prefix++) {
        char t = (*text >= 'A' && *text <= 'Z') ? (char)(*text - 'A' + 'a') : *text;
        if (t != *prefix) {
            return fmi2False;
        }
    }
    return fmi2True;
}

/**
 * Convert the fmuResourceLocation of fmi2Instantiate to a local path
 *
 * FMI 2.0.5, section 2.1.5: "Argument fmuResourceLocation is a URI according
 * to the IETF RFC3986 syntax to indicate the location to the resources
 * directory of the unzipped FMU archive. The following schemes must be
 * understood by the FMU: Mandatory: file with absolute path (either
 * including or omitting the authority component)", with the example
 * "file:///C:/temp/MyFMU/resources or file:/C:/temp/MyFMU/resources".
 *
 * Implementation notes:
 * - The scheme is case-insensitive (RFC 3986, section 3.1)
 * - The authority may be empty (file:///path), localhost
 *   (file://localhost/path) or missing (file:/path). Another host, a
 *   relative path and every other scheme are refused
 * - Percent-encoded bytes (%20 for a space, %C3%A4 for an a-umlaut in UTF-8)
 *   are decoded. A malformed escape or an encoded '\0' is refused
 * - Every other character is taken as it is, also a space, '?' and '#'.
 *   RFC 3986 (section 3.3) would end the path at a '?' (query) or '#'
 *   (fragment), but the location of a resource folder has neither, and
 *   this way a URI built without encoding the path (e.g. for a folder named
 *   "C#") still works. Deliberately lenient: an encoded %3F or %23 gives the
 *   same path
 * - A Windows drive ("/C:/temp") loses the slash in front of it ("C:/temp").
 *   This is done on every platform, so that it can be tested everywhere; a
 *   POSIX path that starts with a drive letter and a colon does not occur
 * - The decoded path is never longer than the URI, so path needs room for
 *   strlen(uri) + 1 bytes
 *
 * Returns fmi2True and the path (UTF-8, without a trailing separator added)
 * in path, or fmi2False if the URI is not a file URI with an absolute path.
 */
static fmi2Boolean resourcePathFromUri(const char* uri, char* path)
{
    if (!startsWithIgnoringCase(uri, "file:")) {
        return fmi2False;
    }
    const char* rest = uri + strlen("file:");

    /* Authority: empty or localhost */
    if (rest[0] == '/' && rest[1] == '/') {
        const char* authority = rest + 2;
        size_t length = strcspn(authority, "/");
        if (length != 0 && !(length == strlen("localhost") && startsWithIgnoringCase(authority, "localhost"))) {
            return fmi2False;
        }
        rest = authority + length;
    }

    /* Absolute path */
    if (rest[0] != '/') {
        return fmi2False;
    }

    /* Percent-decoding */
    size_t length = 0;
    for (const char* c = rest; *c != '\0'; c++) {
        if (*c != '%') {
            path[length++] = *c;
            continue;
        }
        int high = hexDigitValue(c[1]);
        int low = (high >= 0) ? hexDigitValue(c[2]) : -1;
        if (low < 0 || (high == 0 && low == 0)) {
            return fmi2False;
        }
        path[length++] = (char)(high * 16 + low);
        c += 2;
    }
    path[length] = '\0';

    /* Windows drive: "/C:/..." -> "C:/..." */
    fmi2Boolean isLetter = (path[1] >= 'a' && path[1] <= 'z') || (path[1] >= 'A' && path[1] <= 'Z');
    if (isLetter && path[2] == ':' && (path[3] == '/' || path[3] == '\0')) {
        memmove(path, path + 1, length);  /* length bytes: the rest of the path and its '\0' */
    }

    return fmi2True;
}

/**
 * Give the model the path of its resource folder
 *
 * A missing (NULL) or empty fmuResourceLocation is accepted silently: the
 * model then has no resource folder. Any other location that is no file URI
 * with an absolute path is accepted with a warning in the log. Only a model
 * that reads resources needs the folder, and it reports a missing one in its
 * initialization.
 *
 * Returns fmi2False only if memory allocation fails.
 */
static fmi2Boolean setResourcePath(myFMU2* fmu, fmi2String fmuResourceLocation)
{
    if (!fmuResourceLocation || fmuResourceLocation[0] == '\0') {
        return modelSetResourcePath(fmu->model, NULL) ? fmi2True : fmi2False;
    }

    char* path = malloc(strlen(fmuResourceLocation) + 1);
    if (!path) {
        return fmi2False;
    }

    fmi2Boolean isFileUri = resourcePathFromUri(fmuResourceLocation, path);
    if (!isFileUri) {
        logWarningMessage(fmu, "fmuResourceLocation '%s' is not a file URI with an absolute path. "
                               "The model has no resource folder.", fmuResourceLocation);
    }

    fmi2Boolean result = modelSetResourcePath(fmu->model, isFileUri ? path : NULL) ? fmi2True : fmi2False;
    free(path);
    return result;
}

/**
 * Creates an instance of the FMU
 *
 * Implementation notes:
 * - Validates the logger callback, instance name, FMU type and GUID before
 *   anything is allocated
 * - Only Co-Simulation is supported
 * - All memory is allocated with calloc() and freed with free(). The memory
 *   callbacks of the integration tool are not used, which is announced by
 *   canNotUseMemoryManagementFunctions="true" in the modelDescription.xml
 * - Creates model instance from MODEL_DEFINITION; all variables hold
 *   their start values afterwards
 * - Converts fmuResourceLocation to the path of the resource folder of the
 *   model (model->resourcePath, see setResourcePath()). A location that is
 *   no file URI does not make the instantiation fail
 * - On any failure, cleans up partial allocations via fmi2FreeInstance
 */
fmi2Component fmi2Instantiate(
    fmi2String instanceName,
    fmi2Type fmuType,
    fmi2String fmuGUID,
    fmi2String fmuResourceLocation,
    const fmi2CallbackFunctions* functions,
    fmi2Boolean visible,
    fmi2Boolean loggingOn)
{
    /* Unused parameter */
    (void)visible;

    /* Without a logger nothing can be reported */
    if (!functions || !functions->logger) {
        return NULL;
    }

    /* Validate instance name */
    if (!instanceName || instanceName[0] == '\0') {
        return instantiationFailed(functions, instanceName, "Missing instance name.");
    }

    /* Validate FMU type */
    if (fmuType != fmi2CoSimulation) {
        return instantiationFailed(functions, instanceName, "Only Co-Simulation is supported.");
    }

    /* Validate GUID */
    if (!fmuGUID) {
        return instantiationFailed(functions, instanceName, "GUID mismatch: the FMU has the GUID '%s', but "
                                   "fmi2Instantiate was called without one (NULL).", MODEL_DEFINITION.guid);
    }
    if (strcmp(fmuGUID, MODEL_DEFINITION.guid) != 0) {
        return instantiationFailed(functions, instanceName, "GUID mismatch: the FMU has the GUID '%s', but "
                                   "fmi2Instantiate was called with '%s'.", MODEL_DEFINITION.guid, fmuGUID);
    }

    /* Allocate FMU instance (zero-initialized, so all pointers are NULL) */
    myFMU2* myfmu2 = calloc(1, sizeof(myFMU2));
    if (!myfmu2) {
        return instantiationFailed(functions, instanceName, "Memory allocation failed.");
    }

    /* Store callbacks */
    myfmu2->logger = functions->logger;
    myfmu2->componentEnvironment = functions->componentEnvironment;

    /* Copy instance name (the caller may free its string after this call) */
    size_t sizeOfName = strlen(instanceName) + 1;
    myfmu2->instanceName = malloc(sizeOfName);
    if (!myfmu2->instanceName) {
        fmi2FreeInstance((fmi2Component)myfmu2);
        return instantiationFailed(functions, instanceName, "Memory allocation failed.");
    }
    memcpy(myfmu2->instanceName, instanceName, sizeOfName);

    /* Create model instance */
    myfmu2->model = newModel(&MODEL_DEFINITION);
    if (!myfmu2->model) {
        fmi2FreeInstance((fmi2Component)myfmu2);
        return instantiationFailed(functions, instanceName, "Memory allocation failed.");
    }
    myfmu2->layoutHash = modelDataLayoutHash(&MODEL_DEFINITION);

    /* The input derivatives (all 0) and the work memory of a step that
       interpolates the inputs; none for a model without inputs */
    if (MODEL_DEFINITION.sizeOfInputs > 0) {
        myfmu2->inputDerivatives = calloc(1, MODEL_DEFINITION.sizeOfInputs);
        myfmu2->inputsAtCommunicationPoint = calloc(1, MODEL_DEFINITION.sizeOfInputs);
        if (!myfmu2->inputDerivatives || !myfmu2->inputsAtCommunicationPoint) {
            fmi2FreeInstance((fmi2Component)myfmu2);
            return instantiationFailed(functions, instanceName, "Memory allocation failed.");
        }
    }

    /* Outputs are computed when they are read for the first time */
    myfmu2->outputsAreStale = fmi2True;

    /* Initialize logging. loggingOn switches the categories for debugging.
       Errors are logged whatever it is, so that the reason of an fmi2Error
       reaches the integration tool also with its default settings (FMI 2.0.5,
       section 2.1.3, fmi2Error: "Function logger was called in the FMU (see
       below), and it is expected that this function has shown the prepared
       information message to the user"). The integration tool can switch them
       off with fmi2SetDebugLogging */
    myfmu2->logLevel = loggingOn ? logAll : logStatusError;

    /* Set initial state */
    myfmu2->state = stateInstantiated;

    /* Resource folder (after the log level, so that a warning can be logged) */
    if (!setResourcePath(myfmu2, fmuResourceLocation)) {
        fmi2FreeInstance((fmi2Component)myfmu2);
        return instantiationFailed(functions, instanceName, "Memory allocation failed.");
    }

    if (myfmu2->model->resourcePath) {
        logEventMessage(myfmu2, "FMU instantiated. Resource folder: '%s'.", myfmu2->model->resourcePath);
    } else {
        logEventMessage(myfmu2, "FMU instantiated. No resource folder.");
    }
    return (fmi2Component)myfmu2;
}

/**
 * Frees the FMU instance and all associated memory
 *
 * Implementation notes:
 * - NULL-safe (can be called with NULL component)
 * - Can be called in any state, also on a partially created instance
 * - Logs farewell message before cleanup
 * - Frees model via freeModel()
 * - Snapshots taken with fmi2GetFMUstate are not freed here; they belong to
 *   the integration tool until it calls fmi2FreeFMUstate
 */
void fmi2FreeInstance(fmi2Component c)
{
    if (!c) {
        return;
    }

    myFMU2* myfmu2 = (myFMU2*)c;

    logEventMessage(myfmu2, "FMU will be freed from memory.");

    free(myfmu2->instanceName);
    free(myfmu2->inputDerivatives);
    free(myfmu2->inputsAtCommunicationPoint);
    freeModel(myfmu2->model);
    free(myfmu2);
}

/***************************************************
 * FMI 2.0 Setup and Initialization
 ***************************************************/

/**
 * Set up experiment time bounds and tolerance
 *
 * Implementation notes:
 * - A defined tolerance becomes the model's relative tolerance
 *   (model->relTol), otherwise the model's default applies (see
 *   modelDefaultTolerance()). The adaptive integrators choose their step
 *   size from it, BACKWARD_EULER stops Newton's method by it; the other
 *   fixed-step integrators ignore it
 * - A defined tolerance that is not finite and > 0 is ignored with
 *   fmi2Warning; the default applies
 * - Validates stopTime >= startTime if defined
 * - If a stop time is defined, fmi2DoStep refuses to step beyond it
 * - Initializes the internal clock (the model's time) to startTime
 * - Marks the outputs as stale: h(t, x, u) may depend on the time, so they
 *   are recomputed with the new time when they are read next
 */
fmi2Status fmi2SetupExperiment(
    fmi2Component c,
    fmi2Boolean toleranceDefined,
    fmi2Real tolerance,
    fmi2Real startTime,
    fmi2Boolean stopTimeDefined,
    fmi2Real stopTime)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SetupExperiment, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Validate time window */
    if (!isfinite(startTime)) {
        return enterErrorState(myfmu2, "startTime must be finite.");
    }
    if (stopTimeDefined && !(stopTime >= startTime)) {
        return enterErrorState(myfmu2, "stopTime %.16g must be >= startTime %.16g.", stopTime, startTime);
    }

    /* A tolerance that is not finite and > 0 is ignored with a warning. FMI 2.0
       defines no range for it and says "An FMU for Co-Simulation might ignore
       this argument" (fmi2SetupExperiment), so it is no reason to fail */
    fmi2Status status = fmi2OK;
    if (toleranceDefined && !(isfinite(tolerance) && tolerance > 0.0)) {
        logWarningMessage(myfmu2, "tolerance %.16g is ignored: it must be finite and greater than zero. "
                                  "The default tolerance applies.", tolerance);
        toleranceDefined = fmi2False;
        status = fmi2Warning;
    }

    /* Store experiment parameters */
    myfmu2->startTime = startTime;
    myfmu2->stopTimeDefined = stopTimeDefined ? fmi2True : fmi2False;
    myfmu2->stopTime = stopTimeDefined ? stopTime : 0.0;
    myfmu2->model->time = startTime;
    myfmu2->model->relTol = toleranceDefined ? tolerance : modelDefaultTolerance(myfmu2->model->def);

    /* The time changed, and h(t, x, u) may depend on it */
    myfmu2->outputsAreStale = fmi2True;

    const char* toleranceSource = toleranceDefined ? "set by the integration tool" : "default";
    if (stopTimeDefined) {
        logEventMessage(myfmu2, "FMU Experiment set up. Start = %.16g. End = %.16g. Tolerance = %g (%s).",
                        startTime, stopTime, myfmu2->model->relTol, toleranceSource);
    } else {
        logEventMessage(myfmu2, "FMU Experiment set up. Start = %.16g. No end defined. Tolerance = %g (%s).",
                        startTime, myfmu2->model->relTol, toleranceSource);
    }
    return status;
}

/**
 * Switch log categories on or off
 *
 * Categories of this FMU (see LOG_CATEGORIES):
 * - logEvents: lifecycle of the FMU
 * - logStatusWarning: a function returned fmi2Warning or fmi2Discard
 * - logStatusError: a function returned fmi2Error
 * - logFmi2Call: successful calls of fmi2GetXXX, fmi2SetXXX and fmi2DoStep
 * - logStatistics: the cost of every fmi2DoStep, and at fmi2Terminate the
 *   total and the largest of one step
 * - logAll: all of the above
 *
 * Every category is a switch of its own. FMI 2.0.5, section 2.1.5: "If
 * loggingOn == fmi2True, debug logging is enabled for the log categories
 * specified in categories, otherwise it is disabled. [...] If
 * nCategories == 0, loggingOn applies to all log categories".
 *
 * Implementation notes:
 * - loggingOn switches the categories listed, or all of them if
 *   nCategories = 0; the others keep their state. So a master that wants
 *   one category only switches all off first, then that one on
 * - logAll in the list stands for all categories
 * - Errors are logged from fmi2Instantiate on (see there). Switching them off
 *   (logStatusError, logAll or nCategories = 0) is the integration tool's
 *   explicit choice
 * - The message of the switch is logged while logEvents is on: before the
 *   categories are switched off, after they are switched on
 * - Unknown categories are ignored, but reported with fmi2Warning
 */
fmi2Status fmi2SetDebugLogging(
    fmi2Component c,
    fmi2Boolean loggingOn,
    size_t nCategories,
    const fmi2String categories[])
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SetDebugLogging, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Validate categories array (read in both directions) */
    if (nCategories > 0 && categories == NULL) {
        return enterErrorState(myfmu2, "Invalid log categories.");
    }

    /* The categories this call switches: all of them for nCategories = 0,
       else those listed */
    unsigned int switched = logAll;
    size_t numberOfUnknownCategories = 0;

    if (nCategories > 0) {
        switched = logNone;

        for (size_t i = 0; i < nCategories; i++) {
            fmi2Boolean known = fmi2False;

            for (size_t k = 0; categories[i] && k < NUMBER_OF_LOG_CATEGORIES; k++) {
                if (strcmp(categories[i], LOG_CATEGORIES[k].name) == 0) {
                    switched |= LOG_CATEGORIES[k].mask;
                    known = fmi2True;
                    break;
                }
            }

            if (!known) {
                numberOfUnknownCategories++;
            }
        }
    }

    if (loggingOn) {
        myfmu2->logLevel |= switched;
    } else {
        if (numberOfUnknownCategories == 0) {
            if (nCategories == 0) {
                logEventMessage(myfmu2, "Logging switched off.");
            } else {
                logEventMessage(myfmu2, "Log categories switched off.");
            }
        }
        myfmu2->logLevel &= ~switched;
    }

    if (numberOfUnknownCategories > 0) {
        logWarningMessage(myfmu2, "%zu unknown log categories were ignored.", numberOfUnknownCategories);
        return fmi2Warning;
    }

    if (loggingOn) {
        logEventMessage(myfmu2, "Log level set.");
    }
    return fmi2OK;
}

/**
 * Enter initialization mode
 *
 * Implementation notes:
 * - Does not touch any variable: start values were written by
 *   fmi2Instantiate (or fmi2Reset), so values the integration tool has set
 *   since then are kept
 * - The integration tool can keep overriding parameters and states until
 *   fmi2ExitInitializationMode, except states with initial="approx"
 * - A missing fmi2SetupExperiment is tolerated: the experiment then starts
 *   at time 0 and has no stop time
 * - Starts a new initialization (beginInitialization()): the states as the
 *   first initialization finds them are the guesses that every
 *   initialization in this mode starts from. States with initial="approx"
 *   can no longer be set from here on, so the guesses are final
 * - Marks the outputs stale, so that the first read initializes the model
 *   (see refreshOutputs())
 */
fmi2Status fmi2EnterInitializationMode(fmi2Component c)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2EnterInitializationMode, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    beginInitialization(myfmu2->model);
    myfmu2->outputsAreStale = fmi2True;

    /* Update state */
    myfmu2->state = stateInitializationMode;

    logEventMessage(myfmu2, "FMU entered initialization mode.");
    return fmi2OK;
}

/**
 * Exit initialization mode and finalize setup
 *
 * Transitions to step mode, ready for simulation.
 *
 * Implementation notes:
 * - Initializes the model for the current values (see refreshOutputs() and
 *   initializeForCurrentValues()): computes the calculated parameters, then
 *   calls the model's initialize function, which may set the states with
 *   initial="approx" (e.g. to a steady state), then solves the algebraic
 *   equations of a model that has them. If a read in Initialization
 *   Mode has already done so and nothing was set since, that initialization
 *   stands: it started from the same guesses, so it would give the same result
 * - If the model cannot start, the function fails with fmi2Error and logs
 *   the model's reason, also for a numerical failure (SIM_DISCARD): FMI 2.0
 *   has no way to repeat fmi2ExitInitializationMode
 * - A state that is not finite after the initialization is an error as well,
 *   since every step would be discarded
 * - Computes the outputs from the initial states, inputs and parameters
 *   (after solving the algebraic equations, whose failure is an error too),
 *   so that outputs are valid at the first communication point. A Real
 *   output or local variable that is not finite is an error too: the master
 *   starts from these values, and fmi2DoStep would discard every step (a
 *   getter cannot report it, but fmi2ExitInitializationMode can fail)
 */
fmi2Status fmi2ExitInitializationMode(fmi2Component c)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2ExitInitializationMode, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    modelInstance* model = myfmu2->model;

    /* Initialize the model and compute the initial outputs */
    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    size_t failedResult = modelFirstNonFiniteResult(model);
    if (failedResult < model->def->numberOfVariables) {
        const modelVariable* variable = &model->def->variables[failedResult];
        return enterErrorState(myfmu2, "Initialization failed: %s '%s' is not finite.",
                               modelResultKind(variable), variable->name);
    }

    /* Transition state */
    myfmu2->state = stateStepComplete;

    logEventMessage(myfmu2, "FMU initialized.");
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Getting and Setting Variables
 *
 * The value reference of a variable is its index in the variable table of
 * the model definition (the same mapping is used to generate
 * modelDescription.xml). The table tells type, role and storage location,
 * so none of the functions below knows anything about the model.
 *
 * Outputs, local variables and calculated parameters are kept consistent
 * with the other variables: every fmi2SetXXX (and fmi2SetupExperiment, which
 * moves the time) marks them as stale and every fmi2GetXXX recomputes them
 * if needed. In Initialization Mode this includes the initialization of the
 * model (see refreshOutputs()). This way the values read in Initialization
 * Mode are those the simulation starts from, and a model with direct
 * feedthrough (y depends on u) answers with the inputs set last.
 ***************************************************/

/**
 * Name of a variable type for log messages
 */
static const char* typeName(varType type)
{
    switch (type) {
        case VAR_REAL:    return "Real";
        case VAR_INTEGER: return "Integer";
        case VAR_BOOLEAN: return "Boolean";
        case VAR_STRING:  return "String";
    }
    return "unknown";
}

/**
 * Common checks at the start of every fmi2GetXXX / fmi2SetXXX function
 *
 * Validates the component, the FMU state and the argument arrays. Returns
 * the FMU instance or NULL on failure (see enterFunction()).
 */
static myFMU2* enterVariableAccess(
    fmi2Component c,
    unsigned int allowedStates,
    const char* functionName,
    const fmi2ValueReference vr[],
    size_t nvr,
    const void* value)
{
    myFMU2* fmu = enterFunction(c, allowedStates, functionName);
    if (!fmu) {
        return NULL;
    }

    /* Validate argument arrays */
    if (nvr > 0 && (!vr || !value)) {
        enterErrorState(fmu, "%s: invalid value reference or value.", functionName);
        return NULL;
    }

    return fmu;
}

/**
 * Map a value reference to the storage of a model variable
 *
 * Checks that the value reference exists, that the variable has the
 * expected type and, for write access, that the variable may be set in the
 * current FMU state:
 * - Outputs, local variables and calculated parameters can never be set
 * - States with initial="approx" and algebraic variables (initial="approx":
 *   their start value is the guess of the first solution) can only be set
 *   before the initialization
 * - States and fixed parameters can only be set before the simulation
 *   starts (until fmi2ExitInitializationMode)
 * - Inputs and tunable parameters can be set whenever setting is allowed
 *
 * Returns NULL on failure. The error is logged and the FMU enters the
 * error state.
 */
static void* resolveVariable(myFMU2* fmu, fmi2ValueReference vr, varType expectedType, fmi2Boolean forWrite)
{
    const modelDefinition* def = fmu->model->def;

    if (vr >= def->numberOfVariables) {
        enterErrorState(fmu, "Value reference %u does not exist.", vr);
        return NULL;
    }

    const modelVariable* variable = &def->variables[vr];

    if (variable->type != expectedType) {
        enterErrorState(fmu, "Variable '%s' (value reference %u) is of type %s, not %s.",
                        variable->name, vr, typeName(variable->type), typeName(expectedType));
        return NULL;
    }

    if (forWrite) {
        if (variable->role == VAR_OUTPUT) {
            enterErrorState(fmu, "Variable '%s' is an output and cannot be set.", variable->name);
            return NULL;
        }
        if (variable->role == VAR_LOCAL) {
            enterErrorState(fmu, "Variable '%s' is a local variable and cannot be set.", variable->name);
            return NULL;
        }
        if (variable->role == VAR_CALCULATED_PARAMETER) {
            enterErrorState(fmu, "Variable '%s' is a calculated parameter and cannot be set.", variable->name);
            return NULL;
        }

        if (variable->role == VAR_ALGEBRAIC && !(fmu->state & STATE_setBeforeInitialization)) {
            enterErrorState(fmu, "Variable '%s' is an algebraic variable: its start value is a guess "
                                 "(initial=\"approx\") and can only be set before fmi2EnterInitializationMode.",
                            variable->name);
            return NULL;
        }

        /* Discrete states are initial conditions like the states */
        fmi2Boolean isState = variable->role == VAR_STATE || variable->role == VAR_DISCRETE_STATE;

        if (isState && variable->initial == VAR_APPROX && !(fmu->state & STATE_setBeforeInitialization)) {
            enterErrorState(fmu, "Variable '%s' has initial=\"approx\" and can only be set before "
                                 "fmi2EnterInitializationMode.", variable->name);
            return NULL;
        }

        fmi2Boolean onlyBeforeSimulation =
            isState || (variable->role == VAR_PARAMETER && variable->variability == VAR_FIXED);

        if (onlyBeforeSimulation && !(fmu->state & STATE_setBeforeSimulation)) {
            enterErrorState(fmu, "Variable '%s' can only be set before the simulation starts.", variable->name);
            return NULL;
        }
    }

    return modelVariableAddress(fmu->model, vr);
}

/**
 * Set real-valued variables
 *
 * Implementation notes:
 * - Looks up each value reference in the model's variable table
 * - See resolveVariable() for which variables can be set when
 */
fmi2Status fmi2SetReal(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Real value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2SetReal, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Before the loop: a failure in the middle leaves the values before it
       set, so the outputs read in the error state are computed again for
       them (as after a failed fmi2DoStep) */
    myfmu2->outputsAreStale = fmi2True;

    /* Set values */
    for (size_t k = 0; k < nvr; k++) {
        double* variable = resolveVariable(myfmu2, vr[k], VAR_REAL, fmi2True);
        if (!variable) {
            return fmi2Error;
        }
        *variable = value[k];
    }

    logCallMessage(myfmu2, "Values set.");
    return fmi2OK;
}

/**
 * Set integer-valued variables
 *
 * Implementation notes:
 * - Enumeration variables are Integer variables with a declared type. Only
 *   the values of its items can be set: any other value (also one between
 *   two items) is an error. The variable keeps its value
 */
fmi2Status fmi2SetInteger(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Integer value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2SetInteger, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Before the loop: a failure in the middle leaves the values before it
       set, so the outputs read in the error state are computed again for
       them (as after a failed fmi2DoStep) */
    myfmu2->outputsAreStale = fmi2True;

    /* Set values */
    for (size_t k = 0; k < nvr; k++) {
        int* variable = resolveVariable(myfmu2, vr[k], VAR_INTEGER, fmi2True);
        if (!variable) {
            return fmi2Error;
        }

        const modelEnumeration* type = myfmu2->model->def->variables[vr[k]].declaredType;
        if (type && !modelEnumerationHasValue(type, value[k])) {
            return enterErrorState(myfmu2, "Value %d of variable '%s' is not an item of the enumeration '%s'.",
                                   value[k], myfmu2->model->def->variables[vr[k]].name, type->name);
        }

        *variable = value[k];
    }

    logCallMessage(myfmu2, "Values set.");
    return fmi2OK;
}

/**
 * Set boolean-valued variables
 *
 * Implementation notes:
 * - fmi2Boolean is an int (fmi2True / fmi2False), the model stores a bool
 */
fmi2Status fmi2SetBoolean(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Boolean value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2SetBoolean, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Before the loop: a failure in the middle leaves the values before it
       set, so the outputs read in the error state are computed again for
       them (as after a failed fmi2DoStep) */
    myfmu2->outputsAreStale = fmi2True;

    /* Set values */
    for (size_t k = 0; k < nvr; k++) {
        bool* variable = resolveVariable(myfmu2, vr[k], VAR_BOOLEAN, fmi2True);
        if (!variable) {
            return fmi2Error;
        }
        *variable = (value[k] != fmi2False);
    }

    logCallMessage(myfmu2, "Values set.");
    return fmi2OK;
}

/**
 * Set string-valued variables
 *
 * Implementation notes:
 * - Strings are parameters (see resolveVariable() for when fixed and
 *   tunable ones can be set)
 * - The text is copied into the variable's char[MODEL_STRING_SIZE] field, as
 *   FMI 2.0.5 requires (section 2.1.2: "If an fmi2String variable is passed as
 *   input argument to an FMI function and the FMU needs to use the string
 *   later, the FMI function must copy the string before it returns"). The
 *   integration tool may free its strings after the call
 * - A text that does not fit (more than MODEL_STRING_SIZE - 1 bytes) is an
 *   error and is never cut; the variable keeps its value. So is a NULL text
 * - The text may be a pointer returned by fmi2GetString (see modelSetString())
 */
fmi2Status fmi2SetString(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2String value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2SetString, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Before the loop: a failure in the middle leaves the values before it
       set, so the outputs read in the error state are computed again for
       them (as after a failed fmi2DoStep) */
    myfmu2->outputsAreStale = fmi2True;

    /* Set values */
    for (size_t k = 0; k < nvr; k++) {
        if (!resolveVariable(myfmu2, vr[k], VAR_STRING, fmi2True)) {
            return fmi2Error;
        }

        const char* name = myfmu2->model->def->variables[vr[k]].name;
        if (!value[k]) {
            return enterErrorState(myfmu2, "Variable '%s': the value is NULL.", name);
        }
        if (!modelSetString(myfmu2->model, vr[k], value[k])) {
            return enterErrorState(myfmu2, "The value of variable '%s' does not fit: a string can have at most "
                                           "%d bytes.", name, MODEL_STRING_SIZE - 1);
        }
    }

    logCallMessage(myfmu2, "Values set.");
    return fmi2OK;
}

/**
 * Get real-valued variables
 *
 * Implementation notes:
 * - Looks up each value reference in the model's variable table
 * - Every variable (parameter, calculated parameter, input, output, local,
 *   state, algebraic variable) can be read
 * - Calculated parameters, outputs and local variables (and the algebraic
 *   variables, outside the instantiated state) are recomputed first if a
 *   variable was set since the last computation
 * - In Initialization Mode the model is initialized for the current values
 *   first (see refreshOutputs()). If that fails, so does this call, with
 *   fmi2Error and the model's reason: the same error that
 *   fmi2ExitInitializationMode would report. So does a solution of the
 *   algebraic equations that fails while the outputs are recomputed. The
 *   same holds for fmi2GetInteger, fmi2GetBoolean and fmi2GetString
 */
fmi2Status fmi2GetReal(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, fmi2Real value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2GetReal, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    /* Get values */
    for (size_t k = 0; k < nvr; k++) {
        const double* variable = resolveVariable(myfmu2, vr[k], VAR_REAL, fmi2False);
        if (!variable) {
            return fmi2Error;
        }
        value[k] = *variable;
    }

    logCallMessage(myfmu2, "Values retrieved.");
    return fmi2OK;
}

/**
 * Get integer-valued variables
 */
fmi2Status fmi2GetInteger(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, fmi2Integer value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2GetInteger, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    /* Get values */
    for (size_t k = 0; k < nvr; k++) {
        const int* variable = resolveVariable(myfmu2, vr[k], VAR_INTEGER, fmi2False);
        if (!variable) {
            return fmi2Error;
        }
        value[k] = *variable;
    }

    logCallMessage(myfmu2, "Values retrieved.");
    return fmi2OK;
}

/**
 * Get boolean-valued variables
 */
fmi2Status fmi2GetBoolean(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, fmi2Boolean value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2GetBoolean, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    /* Get values */
    for (size_t k = 0; k < nvr; k++) {
        const bool* variable = resolveVariable(myfmu2, vr[k], VAR_BOOLEAN, fmi2False);
        if (!variable) {
            return fmi2Error;
        }
        value[k] = *variable ? fmi2True : fmi2False;
    }

    logCallMessage(myfmu2, "Values retrieved.");
    return fmi2OK;
}

/**
 * Get string-valued variables
 *
 * Implementation notes:
 * - Returns pointers to the texts inside the model instance, nothing is
 *   copied or allocated. FMI 2.0.5 allows this (section 2.1.7: "The strings
 *   returned by fmi2GetString must be copied in the target environment
 *   because the allocated memory for these strings might be deallocated by
 *   the next call to any of the fmi2 interface functions or it might be an
 *   internal string buffer that is reused")
 * - The pointers stay valid until fmi2FreeInstance; the text they point to
 *   changes when the variable is set, reset or restored from an FMU state
 */
fmi2Status fmi2GetString(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, fmi2String value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2GetString, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    /* Get values */
    for (size_t k = 0; k < nvr; k++) {
        const char* variable = resolveVariable(myfmu2, vr[k], VAR_STRING, fmi2False);
        if (!variable) {
            return fmi2Error;
        }
        value[k] = variable;
    }

    logCallMessage(myfmu2, "Values retrieved.");
    return fmi2OK;
}

/***************************************************
 * Interpolation of the inputs over a step
 *
 * fmi2SetRealInputDerivatives sets the first time derivatives du_k of Real
 * inputs, "with respect to the beginning of a communication time step"
 * (FMI 2.0.5, section 4.2.1). The next step moves those inputs along them,
 *
 *     u(t) = u_k + du_k * (t - t_k),
 *
 * from the communication point t_k, where u_k is the value the integration
 * tool set. The model layer gets them through its input provider
 * (model->inputProvider), which writes the inputs for the time of every
 * evaluation of the step. It is installed only for the step and only if a
 * derivative is not 0, so a step without derivatives runs as before, bit
 * for bit. Elsewhere the inputs hold, notably in
 * fmi2GetDirectionalDerivative, whose finite differences move the inputs
 * themselves.
 ***************************************************/

/** The derivative of a Real input, from the Inputs block of the derivatives */
static double inputDerivative(const myFMU2* fmu, const modelVariable* input)
{
    return *(const double*)((const char*)fmu->inputDerivatives + input->offset);
}

static fmi2Boolean isRealInput(const modelVariable* variable)
{
    return variable->role == VAR_INPUT && variable->type == VAR_REAL;
}

/**
 * Whether a derivative of a Real input is set: not 0 (a NaN counts as set,
 * so that the step reports it as an input that is not finite)
 */
static fmi2Boolean inputDerivativesAreSet(const myFMU2* fmu)
{
    const modelDefinition* def = fmu->model->def;

    for (size_t k = 0; k < def->numberOfVariables; k++) {
        if (isRealInput(&def->variables[k]) && inputDerivative(fmu, &def->variables[k]) != 0.0) {
            return fmi2True;
        }
    }
    return fmi2False;
}

/**
 * The input provider of a step: u_k + du_k * (time - t_k) for every Real
 * input with a derivative. An input without one keeps its value bit for
 * bit
 */
static void interpolateInputs(modelInstance* model, double time, void* context)
{
    const myFMU2* fmu = context;
    const modelDefinition* def = model->def;
    double elapsed = time - fmu->communicationPoint;

    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        double derivative = isRealInput(variable) ? inputDerivative(fmu, variable) : 0.0;
        if (derivative != 0.0) {
            double start = *(const double*)((const char*)fmu->inputsAtCommunicationPoint + variable->offset);
            *(double*)((char*)model->inputs + variable->offset) = start + derivative * elapsed;
        }
    }
}

/**
 * Installs the input provider from the current time on, if a derivative is
 * set, and keeps the inputs the integration tool set. Returns whether it did
 */
static fmi2Boolean startInputInterpolation(myFMU2* fmu)
{
    if (!inputDerivativesAreSet(fmu)) {
        return fmi2False;
    }

    modelInstance* model = fmu->model;
    memcpy(fmu->inputsAtCommunicationPoint, model->inputs, model->def->sizeOfInputs);
    fmu->communicationPoint = model->time;
    model->inputProvider = interpolateInputs;
    model->inputProviderContext = fmu;
    return fmi2True;
}

/**
 * Removes the input provider and gives the inputs the values the
 * integration tool set back, so that they read as set; the outputs keep the
 * values of the interpolated inputs
 */
static void endInputInterpolation(myFMU2* fmu)
{
    modelInstance* model = fmu->model;
    model->inputProvider = NULL;
    model->inputProviderContext = NULL;
    memcpy(model->inputs, fmu->inputsAtCommunicationPoint, model->def->sizeOfInputs);
}

/** Sets every input derivative to 0: the inputs hold in the next step */
static void clearInputDerivatives(myFMU2* fmu)
{
    if (fmu->inputDerivatives) {
        memset(fmu->inputDerivatives, 0, fmu->model->def->sizeOfInputs);
    }
}

/***************************************************
 * FMI 2.0 Co-Simulation Execution
 ***************************************************/

/**
 * Perform a simulation step: x(t) -> x(t + communicationStepSize)
 *
 * The step itself is computed by simulateTo() (include/simulation.h), the
 * FMI-agnostic orchestrator: the sub-steps, the integrator contract, the
 * finiteness checks, the rollback and the outputs at the end of the step.
 * This function adds what belongs to FMI: it checks the master's arguments
 * against the FMU, maps the result to an FMI status and keeps the state
 * machine.
 *
 * Implementation notes:
 * - Supports variable communication step sizes (not all tools do)
 * - Validates that the internal clock matches the environment clock. A
 *   difference up to rounding (timeRoundingTolerance()) or up to
 *   CLOCK_WARNING_FRACTION of the step size passes silently; a larger one
 *   up to timeTolerance() is accepted with fmi2Warning; beyond that the call
 *   fails with fmi2Error
 * - The FMU continues from currentCommunicationPoint: "The calling
 *   environment defines the communication points" (FMI 2.0.5, section 4.2.2).
 *   The clock is set to it before simulateTo() saves the start of the step,
 *   so a discarded step rolls back to currentCommunicationPoint, which
 *   fmi2LastSuccessfulTime then reports: the end of the last successful step
 *   in the master's time
 * - Refuses to step beyond the stop time of the experiment (if defined)
 * - The inputs hold their values during the step, but the Real inputs with
 *   a derivative from fmi2SetRealInputDerivatives, which move linearly from
 *   the values set (see startInputInterpolation()). The derivatives hold for
 *   this step only: afterwards they are 0 until they are set again. The
 *   outputs at the end of the step are those of the interpolated inputs,
 *   while the inputs read back the values the integration tool set
 * - Sample hits of a sampled-data model and time events are processed in
 *   [currentCommunicationPoint, currentCommunicationPoint + communicationStepSize):
 *   a hit or an event at the end of the step is processed at the start of
 *   the next one, after the master had the chance to set the inputs, so the
 *   outputs at a communication point show the values before that update.
 *   State events (an event indicator that changes its domain) are located
 *   inside the step and processed there; one within the tolerance of the end
 *   of the step is processed at the start of the next one, like a time
 *   event there. The master sees the effect of an event inside the step at
 *   the next communication point; FMI 2.0 has no way to stop the step there
 * - If a variable was set since the last step, the calculated parameters are
 *   recomputed first, so that the state equation sees them up to date
 * - The step ends exactly at currentCommunicationPoint + communicationStepSize,
 *   so rounding errors do not accumulate over the steps, and the outputs are
 *   evaluated exactly at the communication point
 * - The cost of the step (model->statistics.lastCall) is logged in
 *   logStatistics after simulateTo(), whatever its result; a call refused
 *   before it (the clock, the step size, the stop time) did no work and
 *   logs none
 *
 * Results of simulateTo():
 * - SIM_OK: fmi2OK, or fmi2Warning after a clock difference
 * - SIM_DISCARD, a numerical failure (FMI 2.0.5, section 4.2.2: "fmi2Discard
 *   ... the slave computed successfully only a subinterval of the
 *   communication step"): a state, a Real output, a Real local variable or a
 *   Real discrete state or an event indicator became NaN or infinite, the
 *   integrator, the discrete update or the event update reported a numerical
 *   failure, or Newton's method for the algebraic equations did not converge.
 *   The model is back at currentCommunicationPoint
 *   (not at the last good sub-step), the function returns fmi2Discard and the
 *   FMU enters stateStepFailed. From there the master can read variables and
 *   the status, go back with fmi2SetFMUstate, terminate or reset; fmi2DoStep
 *   is refused. fmi2Discard is only used for numerical failure, never to stop
 *   at an event
 * - SIM_ERROR (too many sub-steps, sample hits or events, an integrator
 *   that breaks its contract, a time event that is NaN or more than 1000
 *   time events at one point in time, more than 1000 state events in a row
 *   that each follow the one before within 1e-9 * max(1, |t|) (chattering or
 *   Zeno behavior), or a discrete update or an event update that reports an
 *   error): fmi2Error with the reason. The model keeps the values it has,
 *   and the outputs are recomputed from them when read. A clock difference is
 *   not reported then, so a rejected call only reports its error
 * - Outputs computed outside fmi2DoStep (when read after a set, or in
 *   fmi2ExitInitializationMode) are not checked: FMI 2.0 has no fmi2Discard
 *   for these functions, and the next step discards
 */
fmi2Status fmi2DoStep(
    fmi2Component c,
    fmi2Real currentCommunicationPoint,
    fmi2Real communicationStepSize,
    fmi2Boolean noSetFMUStatePriorToCurrentPoint)
{
    /* Unused parameter */
    (void)noSetFMUStatePriorToCurrentPoint;

    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2DoStep, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    modelInstance* model = myfmu2->model;

    /* Validate communicationStepSize */
    if (!isfinite(communicationStepSize) || communicationStepSize <= 0.0) {
        return enterErrorState(myfmu2, "communicationStepSize must be finite and greater than zero.");
    }

    /* Validate time synchronization (also fails if currentCommunicationPoint is not finite) */
    if (!(fabs(model->time - currentCommunicationPoint) <= timeTolerance(model->time))) {
        return enterErrorState(myfmu2, "FMU internal clock (%.16g) does not match environment clock (%.16g).",
                               model->time, currentCommunicationPoint);
    }

    /* Validate stop time */
    fmi2Real nextCommunicationPoint = currentCommunicationPoint + communicationStepSize;
    if (myfmu2->stopTimeDefined &&
        nextCommunicationPoint > myfmu2->stopTime + timeTolerance(myfmu2->stopTime)) {
        return enterErrorState(myfmu2, "Step from %.16g to %.16g exceeds the stop time %.16g.",
                               currentCommunicationPoint, nextCommunicationPoint, myfmu2->stopTime);
    }

    /* A clock difference beyond rounding is accepted, but reported once the
       step is computed, so that a rejected call only reports its error */
    fmi2Real internalClock = model->time;
    fmi2Real clockDifference = fabs(internalClock - currentCommunicationPoint);
    fmi2Boolean reportClockDifference =
        clockDifference > fmax(CLOCK_WARNING_FRACTION * communicationStepSize, timeRoundingTolerance(internalClock));

    /* A parameter set since the last step may change the calculated
       parameters, which the state equation may use */
    if (myfmu2->outputsAreStale) {
        computeCalculatedParameters(model);
    }

    /* The master defines the communication points: continue from its clock */
    model->time = currentCommunicationPoint;
    fmi2Boolean interpolated = startInputInterpolation(myfmu2);
    simStatus result = simulateTo(model, nextCommunicationPoint);
    if (interpolated) {
        endInputInterpolation(myfmu2);
    }
    clearInputDerivatives(myfmu2);

    /* The cost of the step, whatever its result: a failed step did its work
       too */
    if (myfmu2->logLevel & logStatistics) {
        char what[96];
        snprintf(what, sizeof(what), "Step from %.16g to %.16g", currentCommunicationPoint,
                 nextCommunicationPoint);
        logCounts(myfmu2, what, &model->statistics.lastCall);
    }

    if (result == SIM_ERROR) {
        /* The model is left as simulateTo() left it (for diagnosis); the
           outputs are marked stale, so that values read in the error state
           match the other variables */
        myfmu2->outputsAreStale = fmi2True;
        return enterErrorState(myfmu2, "%s", model->message);
    }

    if (reportClockDifference) {
        logWarningMessage(myfmu2, "FMU internal clock (%.16g) differs from environment clock (%.16g) by %.3g, "
                                  "%.3g of the step size. The FMU continues from the environment clock.",
                          internalClock, currentCommunicationPoint, clockDifference,
                          clockDifference / communicationStepSize);
    }

    if (result == SIM_DISCARD) {
        /* The outputs and locals were rolled back with the other model data,
           so the stale flag still describes them at currentCommunicationPoint */
        return discardStep(myfmu2, "%s Step from %.16g to %.16g discarded, FMU rolled back to %.16g.",
                           model->message, currentCommunicationPoint, nextCommunicationPoint, model->time);
    }

    myfmu2->outputsAreStale = fmi2False;
    logCallMessage(myfmu2, "FMU stepped to %.16g.", nextCommunicationPoint);
    return reportClockDifference ? fmi2Warning : fmi2OK;
}

/**
 * Cancel asynchronous step (not supported)
 *
 * fmi2DoStep never returns fmi2Pending, so there is never a step to cancel.
 */
fmi2Status fmi2CancelStep(fmi2Component c)
{
    return notSupported(c, __func__);
}

/***************************************************
 * FMI 2.0 Simulation Control
 ***************************************************/

/**
 * Terminate the simulation
 *
 * Signals that the simulation is ending. No resources are freed
 * (that happens in fmi2FreeInstance).
 *
 * Implementation notes:
 * - Logs the counts of the work in logStatistics (see modelStatistics in
 *   model.h): the total since fmi2Instantiate or fmi2Reset, the work outside
 *   fmi2DoStep included, and each count's largest value in one fmi2DoStep
 */
fmi2Status fmi2Terminate(fmi2Component c)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2Terminate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Nothing to cleanup here (done in fmi2FreeInstance) */

    /* The cost of the whole simulation, and the largest of one step: the
       frame a real-time master must budget for */
    logCounts(myfmu2, "Total", &myfmu2->model->statistics.total);
    logCounts(myfmu2, "Largest in one step", &myfmu2->model->statistics.maximum);

    /* Transition state */
    myfmu2->state = stateTerminated;

    logEventMessage(myfmu2, "FMU was terminated.");
    return fmi2OK;
}

/**
 * Reset the FMU to the state right after fmi2Instantiate
 *
 * Per FMI 2.0.5 spec (section 4.2.4), this brings the FMU back to
 * stateInstantiated so the caller can repeat the full initialization
 * cycle (SetupExperiment → EnterInit → ExitInit → DoStep).
 *
 * Implementation notes:
 * - Resets the experiment (start time 0.0, no stop time)
 * - Resets the time to 0.0 and all model variables to their start values,
 *   and starts the counts of the work again (see resetModel())
 * - Preserves instance identity (name, callbacks, log level)
 * - Can be called from any state and is the way out of the error state
 */
fmi2Status fmi2Reset(fmi2Component c)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2Reset, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    /* Reset experiment */
    myfmu2->startTime       = 0.0;
    myfmu2->stopTime        = 0.0;
    myfmu2->stopTimeDefined = fmi2False;

    /* Reset the time and all model variables to their start values */
    resetModel(myfmu2->model);
    clearInputDerivatives(myfmu2);
    myfmu2->outputsAreStale = fmi2True;

    /* Transition to post-instantiation state */
    myfmu2->state = stateInstantiated;

    logEventMessage(myfmu2, "FMU was reset.");
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Status Queries
 *
 * These functions mainly serve asynchronous slaves and slaves that discard
 * steps. This FMU steps synchronously, so a step is always finished when
 * they can be called. It discards a step on numerical failure (see
 * fmi2DoStep), which they report. A status kind that is not available is
 * answered with fmi2Discard, as required by the standard.
 ***************************************************/

/**
 * Common part of the status queries
 *
 * Returns the FMU instance or NULL on failure (see enterFunction()).
 */
static myFMU2* enterStatusQuery(fmi2Component c, const char* functionName, const void* value)
{
    myFMU2* fmu = enterFunction(c, STATE_fmi2GetStatus, functionName);
    if (!fmu) {
        return NULL;
    }

    if (!value) {
        enterErrorState(fmu, "%s: invalid value.", functionName);
        return NULL;
    }

    return fmu;
}

/**
 * Answer a status query for a kind of status the function does not provide
 */
static fmi2Status statusNotAvailable(const myFMU2* fmu, const char* functionName, fmi2StatusKind s)
{
    logWarningMessage(fmu, "%s: status kind %d is not available.", functionName, (int)s);
    return fmi2Discard;
}

/**
 * Status of the last fmi2DoStep
 *
 * Implementation notes:
 * - fmi2DoStepStatus: steps are computed synchronously, so a step is always
 *   finished when this function can be called. The value is the result of
 *   the last fmi2DoStep: fmi2Discard in stateStepFailed, otherwise fmi2OK.
 *   It is derived from the state machine, so a restored FMU state reports
 *   the status of the step it was taken after
 */
fmi2Status fmi2GetStatus(fmi2Component c, const fmi2StatusKind s, fmi2Status* value)
{
    myFMU2* myfmu2 = enterStatusQuery(c, __func__, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (s != fmi2DoStepStatus) {
        return statusNotAvailable(myfmu2, __func__, s);
    }

    *value = (myfmu2->state == stateStepFailed) ? fmi2Discard : fmi2OK;
    return fmi2OK;
}

/**
 * Real-valued status
 *
 * Implementation notes:
 * - fmi2LastSuccessfulTime: end of the last successful step, which is the
 *   internal clock of the FMU. After fmi2DoStep returned fmi2Discard this is
 *   the communication point of the discarded step, because the FMU was
 *   rolled back to it
 */
fmi2Status fmi2GetRealStatus(fmi2Component c, const fmi2StatusKind s, fmi2Real* value)
{
    myFMU2* myfmu2 = enterStatusQuery(c, __func__, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (s != fmi2LastSuccessfulTime) {
        return statusNotAvailable(myfmu2, __func__, s);
    }

    *value = myfmu2->model->time;
    return fmi2OK;
}

/**
 * Integer-valued status (FMI 2.0 defines no status kind of this type)
 */
fmi2Status fmi2GetIntegerStatus(fmi2Component c, const fmi2StatusKind s, fmi2Integer* value)
{
    myFMU2* myfmu2 = enterStatusQuery(c, __func__, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    return statusNotAvailable(myfmu2, __func__, s);
}

/**
 * Boolean-valued status
 *
 * Implementation notes:
 * - fmi2Terminated: the FMU never asks to stop the simulation. After
 *   fmi2DoStep returned fmi2Discard, fmi2False tells the master that the
 *   step may be repeated (e.g. with a smaller step size) instead of
 *   ending the simulation (FMI 2.0.5, section 4.2.3)
 */
fmi2Status fmi2GetBooleanStatus(fmi2Component c, const fmi2StatusKind s, fmi2Boolean* value)
{
    myFMU2* myfmu2 = enterStatusQuery(c, __func__, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (s != fmi2Terminated) {
        return statusNotAvailable(myfmu2, __func__, s);
    }

    *value = fmi2False;
    return fmi2OK;
}

/**
 * String-valued status
 *
 * Implementation notes:
 * - fmi2PendingStatus: no step is ever pending, the answer is an empty string
 */
fmi2Status fmi2GetStringStatus(fmi2Component c, const fmi2StatusKind s, fmi2String* value)
{
    myFMU2* myfmu2 = enterStatusQuery(c, __func__, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (s != fmi2PendingStatus) {
        return statusNotAvailable(myfmu2, __func__, s);
    }

    *value = "";
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 FMU State Management
 *
 * A snapshot (fmuSnapshot) is one block of memory without pointers. It is
 * owned by the integration tool, which frees it with fmi2FreeFMUstate.
 * Because of this layout the serialized FMU state is simply a copy of the
 * snapshot's bytes. It can be read back by the same FMU binary, but not on
 * another platform.
 ***************************************************/

/**
 * Offset in bytes of the input derivatives in a snapshot: behind the header
 * and the model data
 */
static size_t snapshotInputDerivativesOffset(const myFMU2* fmu)
{
    return sizeof(fmuSnapshot) + modelDataSize(fmu->model->def);
}

/**
 * Size in bytes of a snapshot of the model: the header, the model data and
 * the input derivatives
 */
static size_t snapshotSize(const myFMU2* fmu)
{
    return snapshotInputDerivativesOffset(fmu) + fmu->model->def->sizeOfInputs;
}

/**
 * Hash of the model's GUID (FNV-1a)
 *
 * Stored in every snapshot to recognize serialized states of another model.
 */
static uint32_t guidHash(const myFMU2* fmu)
{
    uint32_t hash = 2166136261u;

    for (const char* c = fmu->model->def->guid; *c != '\0'; c++) {
        hash ^= (unsigned char)*c;
        hash *= 16777619u;
    }

    return hash;
}

/**
 * Check that a block of memory is a snapshot of this model
 *
 * Implementation notes:
 * - The state of the state machine must be exactly one state in which a
 *   snapshot can be taken (every state of an instance, see
 *   STATE_fmi2GetFMUstate). The functions check the state as a bitmask, so a
 *   value with more than one bit, which only damaged or crafted serialized
 *   bytes can have, would allow the functions of all its states at once
 * - state & (state - 1) clears the lowest set bit: it is 0 for a single bit
 * - The layout hash refuses a snapshot of a build of the model whose model
 *   data are arranged differently, which the size and the GUID cannot tell
 *   (see modelDataLayoutHash())
 */
static fmi2Boolean snapshotIsValid(const myFMU2* fmu, const fmuSnapshot* snapshot)
{
    return snapshot &&
           snapshot->magic == SNAPSHOT_MAGIC &&
           snapshot->guidHash == guidHash(fmu) &&
           snapshot->layoutHash == fmu->layoutHash &&
           snapshot->state != 0 &&
           (snapshot->state & ~(unsigned int)STATE_fmi2GetFMUstate) == 0 &&
           (snapshot->state & (snapshot->state - 1)) == 0;
}

/**
 * Take a snapshot of the FMU
 *
 * Implementation notes:
 * - If *FMUstate is NULL a new snapshot is allocated, otherwise the
 *   existing one is overwritten (all snapshots of a model have the same size)
 * - Also in the error state, as a snapshot for debugging only; restoring it
 *   brings the FMU back into the error state
 */
fmi2Status fmi2GetFMUstate(fmi2Component c, fmi2FMUstate* FMUstate)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2GetFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (!FMUstate) {
        return enterErrorState(myfmu2, "fmi2GetFMUstate: invalid FMU state.");
    }

    fmuSnapshot* snapshot = *FMUstate;

    if (!snapshot) {
        /* calloc() also zeroes the padding bytes, so that equal snapshots
         * serialize to equal bytes */
        snapshot = calloc(1, snapshotSize(myfmu2));
        if (!snapshot) {
            return enterErrorState(myfmu2, "fmi2GetFMUstate: memory allocation failed.");
        }
    } else if (!snapshotIsValid(myfmu2, snapshot)) {
        return enterErrorState(myfmu2, "fmi2GetFMUstate: invalid FMU state.");
    }

    snapshot->magic           = SNAPSHOT_MAGIC;
    snapshot->guidHash        = guidHash(myfmu2);
    snapshot->layoutHash      = myfmu2->layoutHash;
    snapshot->startTime       = myfmu2->startTime;
    snapshot->stopTime        = myfmu2->stopTime;
    snapshot->stopTimeDefined = myfmu2->stopTimeDefined;
    snapshot->outputsAreStale = myfmu2->outputsAreStale;
    snapshot->state           = myfmu2->state;
    saveModelData(myfmu2->model, snapshot + 1);  /* the model data, right behind the header */
    if (myfmu2->inputDerivatives) {
        memcpy((char*)snapshot + snapshotInputDerivativesOffset(myfmu2), myfmu2->inputDerivatives,
               myfmu2->model->def->sizeOfInputs);
    }

    *FMUstate = snapshot;

    logEventMessage(myfmu2, "FMU state saved at time %.16g.", myfmu2->model->time);
    return fmi2OK;
}

/**
 * Set the FMU back to a snapshot
 *
 * Implementation notes:
 * - Restores variables, clock, experiment and the state of the FMU state
 *   machine
 * - Can be called after a discarded step (stateStepFailed) and in the error
 *   state: this is the way to continue a simulation after a failed step
 *   without starting over. After an error it takes a snapshot from before
 *   the error (FMI 2.0.5, section 2.1.3: "fmi2GetFMUstate was called before
 *   in non-erroneous state"); a snapshot taken in the error state restores
 *   the error state
 * - The snapshot may come from bytes of outside (fmi2DeSerializeFMUstate),
 *   whose header is checked, but not the model data behind it: the restored
 *   strings are ended within their fields and the bools set to true or false
 *   (normalizeModelData()), so that no read runs past a string and no bool
 *   holds another value. Other values are taken as they are
 */
fmi2Status fmi2SetFMUstate(fmi2Component c, fmi2FMUstate FMUstate)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SetFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    const fmuSnapshot* snapshot = FMUstate;

    if (!snapshotIsValid(myfmu2, snapshot)) {
        return enterErrorState(myfmu2, "fmi2SetFMUstate: invalid FMU state.");
    }

    myfmu2->startTime       = snapshot->startTime;
    myfmu2->stopTime        = snapshot->stopTime;
    myfmu2->stopTimeDefined = snapshot->stopTimeDefined;
    myfmu2->outputsAreStale = snapshot->outputsAreStale;
    myfmu2->state           = snapshot->state;
    restoreModelData(myfmu2->model, snapshot + 1);  /* the model data, right behind the header */
    normalizeModelData(myfmu2->model);
    if (myfmu2->inputDerivatives) {
        memcpy(myfmu2->inputDerivatives, (const char*)snapshot + snapshotInputDerivativesOffset(myfmu2),
               myfmu2->model->def->sizeOfInputs);
    }

    logEventMessage(myfmu2, "FMU state restored to time %.16g.", myfmu2->model->time);
    return fmi2OK;
}

/**
 * Free a snapshot
 *
 * Implementation notes:
 * - A NULL snapshot is ignored
 * - Sets *FMUstate to NULL
 * - Can be called in any state
 */
fmi2Status fmi2FreeFMUstate(fmi2Component c, fmi2FMUstate* FMUstate)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2FreeFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (FMUstate && *FMUstate) {
        free(*FMUstate);
        *FMUstate = NULL;
    }

    return fmi2OK;
}

/**
 * Number of bytes needed to serialize a snapshot
 */
fmi2Status fmi2SerializedFMUstateSize(fmi2Component c, fmi2FMUstate FMUstate, size_t* size)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SerializeFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (!snapshotIsValid(myfmu2, FMUstate) || !size) {
        return enterErrorState(myfmu2, "fmi2SerializedFMUstateSize: invalid FMU state or size.");
    }

    *size = snapshotSize(myfmu2);
    return fmi2OK;
}

/**
 * Copy a snapshot into a byte vector provided by the integration tool
 */
fmi2Status fmi2SerializeFMUstate(fmi2Component c, fmi2FMUstate FMUstate, fmi2Byte serializedState[], size_t size)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SerializeFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (!snapshotIsValid(myfmu2, FMUstate) || !serializedState) {
        return enterErrorState(myfmu2, "fmi2SerializeFMUstate: invalid FMU state or byte vector.");
    }

    if (size < snapshotSize(myfmu2)) {
        return enterErrorState(myfmu2, "fmi2SerializeFMUstate: byte vector has %zu bytes, %zu are needed.",
                               size, snapshotSize(myfmu2));
    }

    memcpy(serializedState, FMUstate, snapshotSize(myfmu2));
    return fmi2OK;
}

/**
 * Create a snapshot from a byte vector written by fmi2SerializeFMUstate
 *
 * Implementation notes:
 * - The bytes come from outside (e.g. a file), so size, marker, model and
 *   state are verified before the bytes are accepted as a snapshot. The
 *   model data are not: fmi2SetFMUstate makes their strings and bools valid
 *   when it restores them
 * - The bytes are copied into the snapshot first because the byte vector
 *   need not be aligned for an fmuSnapshot
 * - If *FMUstate is NULL a new snapshot is allocated, otherwise the
 *   existing one is overwritten
 */
fmi2Status fmi2DeSerializeFMUstate(fmi2Component c, const fmi2Byte serializedState[], size_t size, fmi2FMUstate* FMUstate)
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2SerializeFMUstate, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (!serializedState || !FMUstate) {
        return enterErrorState(myfmu2, "fmi2DeSerializeFMUstate: invalid byte vector or FMU state.");
    }

    if (size != snapshotSize(myfmu2)) {
        return enterErrorState(myfmu2, "fmi2DeSerializeFMUstate: byte vector has %zu bytes, %zu are expected.",
                               size, snapshotSize(myfmu2));
    }

    /* Verify the header (a copy, see above) before touching an existing snapshot */
    fmuSnapshot header;
    memcpy(&header, serializedState, sizeof(header));
    if (!snapshotIsValid(myfmu2, &header)) {
        return enterErrorState(myfmu2, "fmi2DeSerializeFMUstate: bytes are not an FMU state of this model.");
    }

    fmuSnapshot* snapshot = *FMUstate;

    if (!snapshot) {
        snapshot = malloc(size);
        if (!snapshot) {
            return enterErrorState(myfmu2, "fmi2DeSerializeFMUstate: memory allocation failed.");
        }
    } else if (!snapshotIsValid(myfmu2, snapshot)) {
        return enterErrorState(myfmu2, "fmi2DeSerializeFMUstate: invalid FMU state.");
    }

    memcpy(snapshot, serializedState, size);
    *FMUstate = snapshot;

    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Directional Derivatives
 ***************************************************/

/**
 * Get a directional derivative: dvUnknown = J * dvKnown, with J the partial
 * derivatives of the unknowns with respect to the knowns (FMI 2.0.5,
 * section 2.1.9)
 *
 * Implementation notes:
 * - The unknowns and knowns are those of the standard. In Initialization
 *   Mode the unknowns are the Real variables of <InitialUnknowns> (outputs
 *   and calculated parameters), the knowns the Real inputs and the Real
 *   variables with initial="exact": parameters, states and discrete states
 *   (section 2.2.8, InitialUnknowns). In every other state the unknowns are
 *   the Real outputs ("The variables listed under <ModelStructure><Outputs>
 *   with type Real"), the knowns the Real inputs ("the vector of Real input
 *   variables of function h", section 2.1.9). Any other value reference is
 *   an error, and so is a value reference that does not exist
 * - Allowed where the state machine table of section 4.2.4 allows it:
 *   Initialization Mode, stepComplete and terminated, and, "for debugging
 *   only" (footnotes 7 and 8), stepFailed, stepCanceled and the error state,
 *   like the getters. Not in instantiated, where the model is not
 *   initialized
 * - The outputs are brought up to date first, as by a getter
 *   (refreshOutputs()), so a failed initialization or solution is reported
 *   the same way. evaluateDirectionalDerivative() then computes the
 *   derivative by forward differences of the outputs; in Initialization Mode
 *   every column is an initialization run for the perturbed values
 * - After fmi2ExitInitializationMode an output gets exactly 0 from an input
 *   that its published dependencies leave out (see modelOutputDependsOn())
 * - The call changes nothing: the model data are restored bit for bit
 * - The standard's call sequence asks for the derivative after fmi2DoStep and
 *   before new inputs are set. Like a read, a call after a set between steps
 *   answers for the inputs that are set
 * - A failed evaluation is an error, as for a getter: only fmi2DoStep may
 *   return fmi2Discard in Co-Simulation (section 2.1.3)
 */
fmi2Status fmi2GetDirectionalDerivative(
    fmi2Component c,
    const fmi2ValueReference vUnknown_ref[],
    size_t nUnknown,
    const fmi2ValueReference vKnown_ref[],
    size_t nKnown,
    const fmi2Real dvKnown[],
    fmi2Real dvUnknown[])
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2GetDirectionalDerivative, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if ((nUnknown > 0 && (!vUnknown_ref || !dvUnknown)) || (nKnown > 0 && (!vKnown_ref || !dvKnown))) {
        return enterErrorState(myfmu2, "%s: invalid value reference or value.", __func__);
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    modelInstance* model = myfmu2->model;
    model->message[0] = '\0';
    simStatus status = evaluateDirectionalDerivative(model, myfmu2->state == stateInitializationMode, vUnknown_ref,
                                                     nUnknown, vKnown_ref, nKnown, dvKnown, dvUnknown);
    if (status != SIM_OK) {
        return enterErrorState(myfmu2, "The directional derivative could not be computed: %s",
                               model->message[0] != '\0' ? model->message : "an evaluation of the model failed.");
    }

    logCallMessage(myfmu2, "Directional derivative computed.");
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Input and Output Derivatives
 ***************************************************/

/* The highest order of fmi2GetRealOutputDerivatives: the same as the
 * maxOutputDerivativeOrder that fmi2ModelDescription.c publishes */
#define MAX_OUTPUT_DERIVATIVE_ORDER 1

/**
 * Set the time derivatives of Real inputs for the next step (FMI 2.0.5,
 * section 4.2.1)
 *
 * Implementation notes:
 * - canInterpolateInputs="true": the next fmi2DoStep moves every Real input
 *   with a first derivative linearly from the value set, u(t) = u_k +
 *   du_k * (t - t_k) (see startInputInterpolation()), and clears the
 *   derivatives afterwards. The standard does not say how long they hold;
 *   for one step, as they are set "with respect to the beginning of a
 *   communication time step"
 * - "Restrictions on using the function are the same as for the
 *   fmi2SetReal function": Real inputs only, in instantiated, Initialization
 *   Mode and stepComplete (state machine table of section 4.2.4). Set before
 *   the first step, the derivatives act in the first step
 * - Order 0 "is not allowed" (section 4.2.1). Higher orders "can be set to
 *   allow higher order interpolation"; the FMU interpolates with the first
 *   derivative only, so it ignores them with fmi2Warning, and a master that
 *   offers more than it uses can go on
 * - Every entry is checked before any derivative is set, so a refused call
 *   sets none
 * - The values at the communication point do not change, so the outputs stay
 *   up to date. A derivative is taken as it is, like a value of
 *   fmi2SetReal: one that is not finite makes the step discard
 */
fmi2Status fmi2SetRealInputDerivatives(
    fmi2Component c,
    const fmi2ValueReference vr[],
    size_t nvr,
    const fmi2Integer order[],
    const fmi2Real value[])
{
    myFMU2* myfmu2 = enterVariableAccess(c, STATE_fmi2SetRealInputDerivatives, __func__, vr, nvr, value);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (nvr > 0 && !order) {
        return enterErrorState(myfmu2, "%s: invalid order.", __func__);
    }

    const modelDefinition* def = myfmu2->model->def;

    for (size_t k = 0; k < nvr; k++) {
        if (!resolveVariable(myfmu2, vr[k], VAR_REAL, fmi2False)) {
            return fmi2Error;
        }
        const modelVariable* variable = &def->variables[vr[k]];
        if (variable->role != VAR_INPUT) {
            return enterErrorState(myfmu2, "%s: variable '%s' (value reference %u) is no input: only inputs "
                                           "have derivatives.", __func__, variable->name, vr[k]);
        }
        if (order[k] < 1) {
            return enterErrorState(myfmu2, "%s: order %d of value reference %u is not allowed: the first "
                                           "derivative is order 1.", __func__, (int)order[k], vr[k]);
        }
    }

    fmi2Status status = fmi2OK;
    for (size_t k = 0; k < nvr; k++) {
        const modelVariable* variable = &def->variables[vr[k]];
        if (order[k] == 1) {
            *(double*)((char*)myfmu2->inputDerivatives + variable->offset) = value[k];
        } else {
            logWarningMessage(myfmu2, "%s: the derivative of order %d of '%s' (value reference %u) is ignored: "
                                      "the inputs are interpolated with their first derivative.", __func__,
                              (int)order[k], variable->name, vr[k]);
            status = fmi2Warning;
        }
    }

    logCallMessage(myfmu2, "Input derivatives set.");
    return status;
}

/**
 * Get the time derivatives of Real outputs at the current time (FMI 2.0.5,
 * section 4.2.1)
 *
 * Implementation notes:
 * - Order 1 only: maxOutputDerivativeOrder="1" (section 4.3.1, "Calling of
 *   fmi2GetRealOutputDerivatives(..) is allowed up to the order defined by
 *   maxOutputDerivativeOrder"), and order 0 "is not allowed" (section
 *   4.2.1). Every order is checked before anything is computed, so a
 *   refused call computes nothing
 * - The value references are those of the Real outputs; any other is an
 *   error, and so is a value reference that does not exist
 * - Allowed where the state machine table of section 4.2.4 allows it:
 *   stepComplete and terminated, and, "for debugging only" (footnotes 7 and
 *   8), stepFailed, stepCanceled and the error state. Not in instantiated
 *   and Initialization Mode
 * - The outputs are brought up to date first, as by a getter
 *   (refreshOutputs()). evaluateOutputDerivatives() then computes the total
 *   derivative in time, with the states along their derivatives, by
 *   forward differences of the outputs. The inputs hold, but those with a
 *   derivative from fmi2SetRealInputDerivatives, which move as in the next
 *   step (see startInputInterpolation()), so their part dh/du * du/dt is in
 *   the difference in time. After fmi2DoStep the derivatives are 0 until
 *   they are set again, so in the standard's call sequence (below) the
 *   inputs hold
 * - The call changes nothing: the model data are restored bit for bit
 * - The standard's call sequence asks for the derivatives after fmi2DoStep
 *   ("The returned outputs correspond to the current slave time", section
 *   4.2.1) and before new inputs are set. Like a read, a call after a set
 *   between steps answers for the inputs that are set
 * - A failed evaluation is an error, as for a getter: only fmi2DoStep may
 *   return fmi2Discard in Co-Simulation (section 2.1.3)
 */
fmi2Status fmi2GetRealOutputDerivatives(
    fmi2Component c,
    const fmi2ValueReference vr[],
    size_t nvr,
    const fmi2Integer order[],
    fmi2Real value[])
{
    myFMU2* myfmu2 = enterFunction(c, STATE_fmi2GetRealOutputDerivatives, __func__);
    if (!myfmu2) {
        return fmi2Error;
    }

    if (nvr > 0 && (!vr || !order || !value)) {
        return enterErrorState(myfmu2, "%s: invalid value reference, order or value.", __func__);
    }

    for (size_t k = 0; k < nvr; k++) {
        if (order[k] < 1) {
            return enterErrorState(myfmu2, "%s: order %d of value reference %u is not allowed: the first "
                                           "derivative is order 1.", __func__, (int)order[k], vr[k]);
        }
        if (order[k] > MAX_OUTPUT_DERIVATIVE_ORDER) {
            return enterErrorState(myfmu2, "%s: the derivative of order %d of value reference %u is not "
                                           "available: maxOutputDerivativeOrder is %d.", __func__,
                                   (int)order[k], vr[k], MAX_OUTPUT_DERIVATIVE_ORDER);
        }
    }

    if (refreshOutputs(myfmu2) != fmi2OK) {
        return fmi2Error;
    }

    modelInstance* model = myfmu2->model;
    model->message[0] = '\0';
    fmi2Boolean interpolated = startInputInterpolation(myfmu2);
    simStatus status = evaluateOutputDerivatives(model, vr, nvr, value);
    if (interpolated) {
        endInputInterpolation(myfmu2);
    }
    if (status != SIM_OK) {
        return enterErrorState(myfmu2, "The output derivatives could not be computed: %s",
                               model->message[0] != '\0' ? model->message : "an evaluation of the model failed.");
    }

    logCallMessage(myfmu2, "Output derivatives computed.");
    return fmi2OK;
}

/***************************************************
 * FMI 2.0 Model Exchange Functions (Stubs)
 *
 * These functions are only applicable to Model Exchange
 * FMUs, not Co-Simulation FMUs. All return fmi2Error.
 ***************************************************/

fmi2Status fmi2SetTime(fmi2Component c, fmi2Real time)
{
    (void)c;
    (void)time;
    return fmi2Error;
}

fmi2Status fmi2SetContinuousStates(fmi2Component c, const fmi2Real x[], size_t nx)
{
    (void)c;
    (void)x;
    (void)nx;
    return fmi2Error;
}

fmi2Status fmi2GetDerivatives(fmi2Component c, fmi2Real derivatives[], size_t nx)
{
    (void)c;
    (void)derivatives;
    (void)nx;
    return fmi2Error;
}

fmi2Status fmi2GetEventIndicators(fmi2Component c, fmi2Real eventIndicators[], size_t ni)
{
    (void)c;
    (void)eventIndicators;
    (void)ni;
    return fmi2Error;
}

fmi2Status fmi2GetContinuousStates(fmi2Component c, fmi2Real x[], size_t nx)
{
    (void)c;
    (void)x;
    (void)nx;
    return fmi2Error;
}

fmi2Status fmi2GetNominalsOfContinuousStates(fmi2Component c, fmi2Real x_nominal[], size_t nx)
{
    (void)c;
    (void)x_nominal;
    (void)nx;
    return fmi2Error;
}

fmi2Status fmi2CompletedIntegratorStep(
    fmi2Component c,
    fmi2Boolean noSetFMUStatePriorToCurrentPoint,
    fmi2Boolean* enterEventMode,
    fmi2Boolean* terminateSimulation)
{
    (void)c;
    (void)noSetFMUStatePriorToCurrentPoint;
    (void)enterEventMode;
    (void)terminateSimulation;
    return fmi2Error;
}

fmi2Status fmi2EnterEventMode(fmi2Component c)
{
    (void)c;
    return fmi2Error;
}

fmi2Status fmi2NewDiscreteStates(fmi2Component c, fmi2EventInfo* eventInfo)
{
    (void)c;
    (void)eventInfo;
    return fmi2Error;
}

fmi2Status fmi2EnterContinuousTimeMode(fmi2Component c)
{
    (void)c;
    return fmi2Error;
}
