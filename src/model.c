#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "model.h"
#include "evaluate.h"

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <share.h>
#endif

/**
 * Allocates a zero-initialized block of the given size.
 *
 * A block of size 0 is valid (e.g. a model without inputs) and is
 * represented by NULL. The return value tells whether the allocation
 * succeeded, since NULL alone cannot distinguish the two cases.
 */
static bool allocateBlock(void** block, size_t size)
{
    if (size == 0) {
        *block = NULL;
        return true;
    }

    *block = calloc(1, size);
    return *block != NULL;
}

/**
 * Size in bytes of the state the definition's integrator keeps from step to
 * step (modelInstance.integratorState), 0 without an integrator
 */
static size_t integratorStateSize(const modelDefinition* def)
{
    return def->integrator ? def->integrator->sizeOfState : 0;
}

/**
 * Size in bytes of the sample clock in the model data (the index of the next
 * sample hit and whether it is set), 0 for a model that is not sampled
 */
static size_t sampleClockSize(const modelDefinition* def)
{
    return modelIsSampled(def) ? sizeof(int64_t) + sizeof(bool) : 0;
}

/**
 * Size in bytes of the reference domains of the event indicators in the
 * model data (one bool per indicator and whether they are set), 0 for a
 * model without event indicators
 */
static size_t eventReferenceSize(const modelDefinition* def)
{
    return def->numberOfEventIndicators > 0 ? def->numberOfEventIndicators * sizeof(bool) + sizeof(bool) : 0;
}

/**
 * Size in bytes of the algebraic variables and their initial guesses in the
 * model data, 0 for a model without algebraic variables
 */
static size_t algebraicDataSize(const modelDefinition* def)
{
    return 2 * def->numberOfAlgebraics * sizeof(double);
}

/**
 * Implementation notes for newModel():
 * - Uses calloc() for the instance so that freeModel() can clean up a
 *   partially allocated instance (unallocated blocks are NULL)
 * - Blocks of size 0 are not allocated and stay NULL
 * - stepStart is never empty: the model data always contain time and relTol
 * - The work memory of the Jacobian (jacobian, iterationMatrix, pivots,
 *   jacobianScratch, timeDerivative) is allocated only for a model with
 *   states whose integrator needs it (.needsJacobian); otherwise it stays
 *   NULL, and evaluateJacobian() refuses to run
 * - The state of the integrator is sized by the definition's integrator, like
 *   its work memory, but is part of the model data
 * - The discrete states and their initial guesses are two blocks of
 *   sizeOfDiscreteStates bytes
 * - A model with event indicators gets their values, the work memory of the
 *   location of a state event (the indicators at both ends of the bracket and
 *   three copies of the model data) and the reference domains; a model
 *   without them gets none of it
 * - A model with algebraic variables gets them, their initial guesses, their
 *   nominal values and the work memory of their Newton iteration (residuals,
 *   Jacobian, pivots, ALGEBRAIC_SCRATCH_VECTORS vectors); a model without
 *   them gets none of it
 * - A model with a mass matrix (getMassMatrix) gets the matrix (nx * nx)
 *   and the pivots of its LU decomposition (nx), work memory of
 *   evaluateDerivatives(); a model without one gets neither. They are kept
 *   apart from jacobian and pivots, because an implicit method keeps the LU
 *   of its iteration matrix there while its stages evaluate the derivatives.
 *   With the work memory of the Jacobian it also gets the LU of M at the
 *   unperturbed point of a derivative (nx * nx) and two vectors there (2 * nx),
 *   apart from massMatrix, which getMassMatrix writes at the perturbed points
 * - Every model gets the work memory of the directional derivatives
 *   (derivativeBase: a parameter block and an output block), so that they
 *   allocate nothing when they are called; a model without parameters and
 *   outputs gets none
 * - A model with its own directional derivative of the outputs
 *   (getOutputDirectionalDerivative) gets the direction (an input block) and
 *   the derivative (an output block); a model without one gets neither
 * - The nominal values of the states and the algebraic variables are looked
 *   up in the variable table once here (modelStateNominal() and
 *   modelAlgebraicNominal() search it), so that an error norm or a finite
 *   difference reads them in constant time. They follow from the definition
 *   alone, so resetModel() leaves them as they are
 * - Start values and function pointers are set by resetModel()
 */
modelInstance* newModel(const modelDefinition* def)
{
    if (!def) {
        return NULL;
    }

    modelInstance* model = calloc(1, sizeof(modelInstance));
    if (!model) {
        return NULL;
    }

    model->def = def;

    /* Allocate and zero-initialize all storage blocks; the work memory is
       what the definition's integrator needs */
    size_t sizeOfStates = def->numberOfStates * sizeof(double);
    size_t scratchVectors = def->integrator ? def->integrator->scratchVectors : 0;
    size_t sizeOfIntegratorState = integratorStateSize(def);
    bool needsJacobian = def->integrator && def->integrator->needsJacobian;
    size_t jacobianOrder = needsJacobian ? def->numberOfStates : 0;
    size_t sizeOfMatrix = jacobianOrder * jacobianOrder * sizeof(double);
    size_t sizeOfVector = jacobianOrder * sizeof(double);
    size_t numberOfIndicators = def->numberOfEventIndicators;
    size_t sizeOfIndicators = numberOfIndicators * sizeof(double);
    size_t sizeOfEventData = numberOfIndicators > 0 ? modelDataSize(def) : 0;
    size_t numberOfAlgebraics = def->numberOfAlgebraics;
    size_t sizeOfAlgebraics = numberOfAlgebraics * sizeof(double);
    size_t massMatrixOrder = def->getMassMatrix ? def->numberOfStates : 0;
    size_t massMatrixDerivativeOrder = def->getMassMatrix ? jacobianOrder : 0;
    bool ownDirectionalDerivative = def->getOutputDirectionalDerivative != NULL;
    if (!allocateBlock(&model->params, def->sizeOfParams) ||
        !allocateBlock(&model->inputs, def->sizeOfInputs) ||
        !allocateBlock(&model->outputs, def->sizeOfOutputs) ||
        !allocateBlock(&model->locals, def->sizeOfLocals) ||
        !allocateBlock(&model->internals, def->sizeOfInternals) ||
        !allocateBlock((void**)&model->states, sizeOfStates) ||
        !allocateBlock((void**)&model->stateDerivatives, sizeOfStates) ||
        !allocateBlock((void**)&model->initialGuess, sizeOfStates) ||
        !allocateBlock((void**)&model->stateNominals, sizeOfStates) ||
        !allocateBlock((void**)&model->scratch, scratchVectors * sizeOfStates) ||
        !allocateBlock((void**)&model->jacobian, sizeOfMatrix) ||
        !allocateBlock((void**)&model->iterationMatrix, sizeOfMatrix) ||
        !allocateBlock((void**)&model->pivots, jacobianOrder * sizeof(size_t)) ||
        !allocateBlock((void**)&model->jacobianScratch, sizeOfVector) ||
        !allocateBlock((void**)&model->timeDerivative, sizeOfVector) ||
        !allocateBlock(&model->integratorState, sizeOfIntegratorState) ||
        !allocateBlock(&model->discreteStates, def->sizeOfDiscreteStates) ||
        !allocateBlock(&model->discreteInitialGuess, def->sizeOfDiscreteStates) ||
        !allocateBlock(&model->stepStart, modelDataSize(def)) ||
        !allocateBlock((void**)&model->eventIndicators, sizeOfIndicators) ||
        !allocateBlock((void**)&model->eventIndicatorsLeft, sizeOfIndicators) ||
        !allocateBlock((void**)&model->eventIndicatorsRight, sizeOfIndicators) ||
        !allocateBlock(&model->eventStepStart, sizeOfEventData) ||
        !allocateBlock(&model->eventStepEnd, sizeOfEventData) ||
        !allocateBlock(&model->eventBracketEnd, sizeOfEventData) ||
        !allocateBlock((void**)&model->eventIndicatorReference, numberOfIndicators * sizeof(bool)) ||
        !allocateBlock((void**)&model->algebraics, sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->algebraicInitialGuess, sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->algebraicNominals, sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->algebraicResiduals, sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->algebraicJacobian, numberOfAlgebraics * sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->algebraicPivots, numberOfAlgebraics * sizeof(size_t)) ||
        !allocateBlock((void**)&model->algebraicScratch, ALGEBRAIC_SCRATCH_VECTORS * sizeOfAlgebraics) ||
        !allocateBlock((void**)&model->massMatrix, massMatrixOrder * massMatrixOrder * sizeof(double)) ||
        !allocateBlock((void**)&model->massMatrixPivots, massMatrixOrder * sizeof(size_t)) ||
        !allocateBlock((void**)&model->massMatrixDecomposition,
                       massMatrixDerivativeOrder * massMatrixDerivativeOrder * sizeof(double)) ||
        !allocateBlock((void**)&model->massMatrixScratch, 2 * massMatrixDerivativeOrder * sizeof(double)) ||
        !allocateBlock(&model->derivativeBase, def->sizeOfParams + def->sizeOfOutputs) ||
        !allocateBlock(&model->inputDirection, ownDirectionalDerivative ? def->sizeOfInputs : 0) ||
        !allocateBlock(&model->outputDirectionalDerivative, ownDirectionalDerivative ? def->sizeOfOutputs : 0)) {
        freeModel(model);
        return NULL;
    }

    for (size_t i = 0; i < def->numberOfStates; i++) {
        model->stateNominals[i] = modelStateNominal(def, i);
    }
    for (size_t i = 0; i < numberOfAlgebraics; i++) {
        model->algebraicNominals[i] = modelAlgebraicNominal(def, i);
    }

    /* Apply start values and bind function pointers */
    resetModel(model);

    return model;
}

/**
 * Implementation notes for resetModel():
 * - memset() on a NULL block is avoided by checking the block size
 * - Start values are stored as double in the variable table and converted
 *   to the variable's type here
 * - The start value of a string is the text .startString (NULL = ""). It is
 *   written with modelSetString(), so a start value that does not fit (the
 *   build refuses it, but a definition that bypasses the build may have
 *   one) leaves the zeroed field "" instead of writing past it
 */
void resetModel(modelInstance* model)
{
    if (!model) {
        return;
    }

    const modelDefinition* def = model->def;
    size_t sizeOfStates = def->numberOfStates * sizeof(double);

    /* Every simulation starts at time 0 unless the caller sets another start */
    model->time = 0.0;

    /* The model's suggested tolerance, unless the caller defines another one */
    model->relTol = modelDefaultTolerance(def);

    /* Zero all storage blocks */
    if (def->sizeOfParams > 0) {
        memset(model->params, 0, def->sizeOfParams);
    }
    if (def->sizeOfInputs > 0) {
        memset(model->inputs, 0, def->sizeOfInputs);
    }
    if (def->sizeOfOutputs > 0) {
        memset(model->outputs, 0, def->sizeOfOutputs);
    }
    if (def->sizeOfLocals > 0) {
        memset(model->locals, 0, def->sizeOfLocals);
    }
    if (def->sizeOfInternals > 0) {
        memset(model->internals, 0, def->sizeOfInternals);
    }
    if (sizeOfStates > 0) {
        memset(model->states, 0, sizeOfStates);
        memset(model->stateDerivatives, 0, sizeOfStates);
        memset(model->initialGuess, 0, sizeOfStates);
    }
    if (def->sizeOfDiscreteStates > 0) {
        memset(model->discreteStates, 0, def->sizeOfDiscreteStates);
        memset(model->discreteInitialGuess, 0, def->sizeOfDiscreteStates);
    }
    if (def->numberOfAlgebraics > 0) {
        memset(model->algebraics, 0, def->numberOfAlgebraics * sizeof(double));
        memset(model->algebraicInitialGuess, 0, def->numberOfAlgebraics * sizeof(double));
    }

    /* The integrator starts without memory of earlier steps (e.g. no
       step-size guess) */
    size_t sizeOfIntegratorState = integratorStateSize(def);
    if (sizeOfIntegratorState > 0) {
        memset(model->integratorState, 0, sizeOfIntegratorState);
    }

    /* The next initialization takes new guesses */
    model->hasInitialGuess = false;

    /* The first simulation step finds the next sample hit from its start time */
    model->nextSampleIndex = 0;
    model->hasSampleIndex = false;

    /* ... and takes the domains of the event indicators at its start */
    if (def->numberOfEventIndicators > 0) {
        memset(model->eventIndicatorReference, 0, def->numberOfEventIndicators * sizeof(bool));
    }
    model->hasEventIndicatorReference = false;

    /* The counts of the work start again, like a new instance */
    memset(&model->statistics, 0, sizeof(model->statistics));

    /* No LU of dg/dw is kept for reuse (see evaluateAlgebraics()) */
    model->reuseAlgebraicJacobian = false;
    model->algebraicJacobianKept = false;

    /* Write the start value of every published variable */
    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        void* address = modelVariableAddress(model, k);

        switch (variable->type) {
            case VAR_REAL:
                *(double*)address = variable->start;
                break;
            case VAR_INTEGER:
                *(int*)address = (int)variable->start;
                break;
            case VAR_BOOLEAN:
                *(bool*)address = (variable->start != 0.0);
                break;
            case VAR_STRING:
                modelSetString(model, k, variable->startString ? variable->startString : "");
                break;
        }
    }

    /* Bind function pointers */
    model->getStateDerivatives = def->getStateDerivatives;
    model->integrator = def->integrator;
    model->getOutputs = def->getOutputs;
    model->getJacobian = def->getJacobian;
    model->getTimeDerivative = def->getTimeDerivative;
    model->getOutputDirectionalDerivative = def->getOutputDirectionalDerivative;

    /* No error so far */
    model->message[0] = '\0';
}

double modelDefaultTolerance(const modelDefinition* def)
{
    if (!def || !(def->defaultExperiment.tolerance > 0.0)) {
        return MODEL_DEFAULT_TOLERANCE;
    }

    return def->defaultExperiment.tolerance;
}

bool modelEnumerationHasValue(const modelEnumeration* type, int value)
{
    if (!type) {
        return false;
    }

    for (size_t k = 0; k < type->numberOfItems; k++) {
        if (type->items[k].value == value) {
            return true;
        }
    }
    return false;
}

/**
 * Implementation notes for modelSetString():
 * - The length is counted by a loop that stops after MODEL_STRING_SIZE
 *   bytes, so a value that is far too long (or not terminated within that
 *   range) is never read further than needed to refuse it. strnlen() would
 *   do the same, but it is not part of C11
 * - memmove() instead of memcpy() or strcpy(): value may point into the
 *   variable itself, e.g. if an FMI master passes back the pointer it got
 *   from fmi2GetString
 * - The bytes behind the text are zeroed, so the field only depends on the
 *   text and not on longer texts it held before. Equal model data then
 *   also have equal bytes (e.g. two serialized FMU states)
 * - A string whose field is not MODEL_STRING_SIZE bytes is never written:
 *   the build refuses such a definition, and a definition that bypasses the
 *   build must not make this function write past the field
 */
bool modelSetString(modelInstance* model, size_t index, const char* value)
{
    if (!model || !value || index >= model->def->numberOfVariables) {
        return false;
    }

    const modelVariable* variable = &model->def->variables[index];
    if (variable->type != VAR_STRING || variable->size != MODEL_STRING_SIZE) {
        return false;
    }

    size_t length = 0;
    while (length < MODEL_STRING_SIZE && value[length] != '\0') {
        length++;
    }
    if (length == MODEL_STRING_SIZE) {
        return false;
    }

    char* field = modelVariableAddress(model, index);
    memmove(field, value, length + 1);
    memset(field + length + 1, 0, MODEL_STRING_SIZE - (length + 1));
    return true;
}

void computeCalculatedParameters(modelInstance* model)
{
    if (model && model->def->calculateParameters) {
        model->def->calculateParameters(model);
    }
}

void beginInitialization(modelInstance* model)
{
    if (model) {
        model->hasInitialGuess = false;
    }
}

/**
 * Implementation notes for initializeModel():
 * - The guesses are taken by the first call, not by beginInitialization():
 *   a caller that never calls beginInitialization() (e.g. a standalone
 *   simulation) gets an initialization from the states it set, as before
 * - All states are taken, but only those with .initial = VAR_APPROX are set
 *   back: initialize may only replace these, and the others keep the values
 *   the caller set in the meantime (FMI: states with initial="exact" can
 *   still be set in Initialization Mode). The same holds for the discrete
 *   states, whose fields are set back one by one (offset and size from the
 *   variable table), because they may have different types
 * - A call that fails keeps the guesses, so the next call starts from them
 * - The algebraic variables are always guesses (they are published with
 *   initial="approx"), so a later call sets all of them back
 * - The calculated parameters are computed after the guesses are set back
 *   and before initialize, so that the model's initialize function can use
 *   them
 * - The algebraic equations are solved last, for the states initialize has
 *   left, so that they are consistent with the values the simulation starts
 *   from. An initialize that needs them for its own work calls
 *   evaluateAlgebraics() itself, and it validates the parameters before a
 *   solution could fail on them
 */
simStatus initializeModel(modelInstance* model)
{
    if (!model) {
        return SIM_ERROR;
    }

    const modelDefinition* def = model->def;

    if (!model->hasInitialGuess) {
        if (def->numberOfStates > 0) {
            memcpy(model->initialGuess, model->states, def->numberOfStates * sizeof(double));
        }
        if (def->sizeOfDiscreteStates > 0) {
            memcpy(model->discreteInitialGuess, model->discreteStates, def->sizeOfDiscreteStates);
        }
        if (def->numberOfAlgebraics > 0) {
            memcpy(model->algebraicInitialGuess, model->algebraics, def->numberOfAlgebraics * sizeof(double));
        }
        model->hasInitialGuess = true;
    } else {
        for (size_t k = 0; k < def->numberOfVariables; k++) {
            const modelVariable* variable = &def->variables[k];
            if (variable->initial != VAR_APPROX) {
                continue;
            }
            if (variable->role == VAR_STATE) {
                size_t index = variable->offset / sizeof(double);
                model->states[index] = model->initialGuess[index];
            } else if (variable->role == VAR_DISCRETE_STATE) {
                memcpy((char*)model->discreteStates + variable->offset,
                       (const char*)model->discreteInitialGuess + variable->offset, variable->size);
            }
        }
        if (def->numberOfAlgebraics > 0) {
            memcpy(model->algebraics, model->algebraicInitialGuess, def->numberOfAlgebraics * sizeof(double));
        }
    }

    computeCalculatedParameters(model);

    if (def->initialize) {
        simStatus status = def->initialize(model);
        if (status != SIM_OK) {
            return status;
        }
    }
    return evaluateAlgebraics(model);
}

/**
 * Formats a message into model->message, shared by modelError() and
 * modelDiscard(). vsnprintf() truncates a message that does not fit and
 * always terminates it.
 */
static void formatMessage(modelInstance* model, const char* format, va_list args)
{
    if (model && format) {
        vsnprintf(model->message, sizeof(model->message), format, args);
    }
}

simStatus modelError(modelInstance* model, const char* format, ...)
{
    va_list args;
    va_start(args, format);
    formatMessage(model, format, args);
    va_end(args);
    return SIM_ERROR;
}

simStatus modelDiscard(modelInstance* model, const char* format, ...)
{
    va_list args;
    va_start(args, format);
    formatMessage(model, format, args);
    va_end(args);
    return SIM_DISCARD;
}

/**
 * Finds the variable of a state or an algebraic variable (role), shared by
 * modelStateName(), modelStateNominal() and modelAlgebraicNominal(). Such a
 * variable is identified by its offset in its vector of doubles, which the
 * STATE() and ALGEBRAIC() macros fill in from the struct field. Returns NULL
 * if there is none (or def is NULL).
 */
static const modelVariable* vectorVariable(const modelDefinition* def, varRole role, size_t index)
{
    if (def) {
        for (size_t k = 0; k < def->numberOfVariables; k++) {
            const modelVariable* variable = &def->variables[k];
            if (variable->role == role && variable->offset == index * sizeof(double)) {
                return variable;
            }
        }
    }
    return NULL;
}

const char* modelStateName(const modelDefinition* def, size_t index)
{
    const modelVariable* variable = vectorVariable(def, VAR_STATE, index);
    return variable ? variable->name : "?";
}

/**
 * Implementation notes for modelStateNominal():
 * - "nominal > 0" is false for NaN too, so a definition that bypasses the
 *   build never gets a nominal that would make an increment 0 or NaN
 */
double modelStateNominal(const modelDefinition* def, size_t index)
{
    const modelVariable* variable = vectorVariable(def, VAR_STATE, index);
    return (variable && variable->nominal > 0.0) ? variable->nominal : 1.0;
}

double modelAlgebraicNominal(const modelDefinition* def, size_t index)
{
    const modelVariable* variable = vectorVariable(def, VAR_ALGEBRAIC, index);
    return (variable && variable->nominal > 0.0) ? variable->nominal : 1.0;
}

double modelVariableNominal(const modelDefinition* def, size_t index)
{
    if (!def || index >= def->numberOfVariables) {
        return 1.0;
    }
    double nominal = def->variables[index].nominal;
    return nominal > 0.0 ? nominal : 1.0;
}

/**
 * Implementation notes for modelOutputDependsOn():
 * - The names are separated by one or more spaces; a name matches only as a
 *   whole ("u" does not match "u2")
 * - The build checks that every name is an input of the model and appears
 *   once; the function itself only compares names
 */
bool modelOutputDependsOn(const modelDefinition* def, size_t output, size_t input)
{
    if (!def || output >= def->numberOfVariables || input >= def->numberOfVariables ||
        def->variables[output].role != VAR_OUTPUT || def->variables[input].role != VAR_INPUT) {
        return false;
    }

    const char* list = def->variables[output].dependsOn;
    if (!list) {
        return true;
    }

    const char* name = def->variables[input].name;
    size_t nameLength = strlen(name);
    for (const char* entry = list; *entry != '\0';) {
        if (*entry == ' ') {
            entry++;
            continue;
        }
        size_t length = strcspn(entry, " ");
        if (length == nameLength && strncmp(entry, name, length) == 0) {
            return true;
        }
        entry += length;
    }
    return false;
}

size_t modelFirstNonFiniteState(const modelInstance* model)
{
    size_t k = 0;
    while (k < model->def->numberOfStates && isfinite(model->states[k])) {
        k++;
    }
    return k;
}

size_t modelFirstNonFiniteDiscreteState(modelInstance* model)
{
    const modelDefinition* def = model->def;

    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        if (variable->role == VAR_DISCRETE_STATE && variable->type == VAR_REAL &&
            !isfinite(*(const double*)modelVariableAddress(model, k))) {
            return k;
        }
    }
    return def->numberOfVariables;
}

/**
 * Implementation notes for modelIsSampled():
 * - "sampleTime > 0" is false for NaN, so a definition that bypasses the
 *   build with a NaN sample time is not sampled; simulateTo() refuses a
 *   discreteUpdate without a valid sample time
 */
bool modelIsSampled(const modelDefinition* def)
{
    return def && def->discreteUpdate && def->sampleTime > 0.0;
}

size_t modelFirstNonFiniteResult(modelInstance* model)
{
    const modelDefinition* def = model->def;

    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        if ((variable->role == VAR_OUTPUT || variable->role == VAR_LOCAL) && variable->type == VAR_REAL &&
            !isfinite(*(const double*)modelVariableAddress(model, k))) {
            return k;
        }
    }
    return def->numberOfVariables;
}

const char* modelResultKind(const modelVariable* variable)
{
    return (variable->role == VAR_LOCAL) ? "Local variable" : "Output";
}

/**
 * Implementation notes for modelVariableAddress():
 * - The variable's role selects the storage block
 * - Pointer arithmetic is done on char* because the offset is in bytes
 */
void* modelVariableAddress(modelInstance* model, size_t index)
{
    if (!model || index >= model->def->numberOfVariables) {
        return NULL;
    }

    const modelVariable* variable = &model->def->variables[index];
    char* block = NULL;

    switch (variable->role) {
        case VAR_PARAMETER:
            block = model->params;
            break;
        case VAR_INPUT:
            block = model->inputs;
            break;
        case VAR_OUTPUT:
            block = model->outputs;
            break;
        case VAR_STATE:
            block = (char*)model->states;
            break;
        case VAR_LOCAL:
            block = model->locals;
            break;
        case VAR_CALCULATED_PARAMETER:
            block = model->params;
            break;
        case VAR_DISCRETE_STATE:
            block = model->discreteStates;
            break;
        case VAR_ALGEBRAIC:
            block = (char*)model->algebraics;
            break;
    }

    return block + variable->offset;
}

/**
 * Copies one storage block and returns the position behind it.
 *
 * Blocks of size 0 are NULL and are skipped (memcpy() must not be called
 * with NULL, not even for 0 bytes).
 */
static char* copyBlock(char* position, void* block, size_t size, bool save)
{
    if (size > 0) {
        if (save) {
            memcpy(position, block, size);
        } else {
            memcpy(block, position, size);
        }
    }
    return position + size;
}

/**
 * Copies all storage blocks to (save) or from (restore) a buffer.
 *
 * Using one function for both directions guarantees that the blocks are
 * written and read in the same order. New blocks are appended at the end,
 * so a model that does not use them keeps the same buffer layout.
 */
static void copyModelData(modelInstance* model, char* buffer, bool save)
{
    const modelDefinition* def = model->def;
    size_t sizeOfStates = def->numberOfStates * sizeof(double);
    char* position = buffer;

    position = copyBlock(position, &model->time, sizeof(double), save);
    position = copyBlock(position, &model->relTol, sizeof(double), save);
    position = copyBlock(position, model->params, def->sizeOfParams, save);
    position = copyBlock(position, model->inputs, def->sizeOfInputs, save);
    position = copyBlock(position, model->outputs, def->sizeOfOutputs, save);
    position = copyBlock(position, model->states, sizeOfStates, save);
    position = copyBlock(position, model->stateDerivatives, sizeOfStates, save);
    position = copyBlock(position, model->internals, def->sizeOfInternals, save);
    position = copyBlock(position, model->locals, def->sizeOfLocals, save);
    position = copyBlock(position, model->initialGuess, sizeOfStates, save);
    position = copyBlock(position, &model->hasInitialGuess, sizeof(bool), save);
    position = copyBlock(position, model->integratorState, integratorStateSize(def), save);
    position = copyBlock(position, model->discreteStates, def->sizeOfDiscreteStates, save);
    position = copyBlock(position, model->discreteInitialGuess, def->sizeOfDiscreteStates, save);
    if (sampleClockSize(def) > 0) {
        position = copyBlock(position, &model->nextSampleIndex, sizeof(int64_t), save);
        position = copyBlock(position, &model->hasSampleIndex, sizeof(bool), save);
    }
    if (eventReferenceSize(def) > 0) {
        position = copyBlock(position, model->eventIndicatorReference, def->numberOfEventIndicators * sizeof(bool),
                             save);
        position = copyBlock(position, &model->hasEventIndicatorReference, sizeof(bool), save);
    }
    if (algebraicDataSize(def) > 0) {
        size_t sizeOfAlgebraics = def->numberOfAlgebraics * sizeof(double);
        position = copyBlock(position, model->algebraics, sizeOfAlgebraics, save);
        copyBlock(position, model->algebraicInitialGuess, sizeOfAlgebraics, save);
    }
}

size_t modelDataSize(const modelDefinition* def)
{
    if (!def) {
        return 0;
    }

    /* states, state derivatives and initial guesses: 3 vectors of nx doubles;
       discrete states and their initial guesses: 2 blocks */
    return 2 * sizeof(double) + def->sizeOfParams + def->sizeOfInputs + def->sizeOfOutputs +
           3 * def->numberOfStates * sizeof(double) + def->sizeOfInternals + def->sizeOfLocals + sizeof(bool) +
           integratorStateSize(def) + 2 * def->sizeOfDiscreteStates + sampleClockSize(def) +
           eventReferenceSize(def) + algebraicDataSize(def);
}

/* 32-bit FNV-1a, the hash of modelDataLayoutHash() */
#define FNV_OFFSET_BASIS 2166136261u
#define FNV_PRIME        16777619u

static uint32_t hashBytes(uint32_t hash, const void* bytes, size_t length)
{
    const unsigned char* byte = bytes;
    for (size_t k = 0; k < length; k++) {
        hash ^= byte[k];
        hash *= FNV_PRIME;
    }
    return hash;
}

/* A number as 8 bytes, the least significant first, so that neither the
   width of its type nor the byte order of the machine change the hash */
static uint32_t hashNumber(uint32_t hash, unsigned long long value)
{
    for (int k = 0; k < 8; k++) {
        unsigned char byte = (unsigned char)(value >> (8 * k));
        hash = hashBytes(hash, &byte, 1);
    }
    return hash;
}

/* A text with its terminating '\0', so that "ab" + "c" and "a" + "bc" differ;
   NULL counts as "" */
static uint32_t hashText(uint32_t hash, const char* text)
{
    const char* value = text ? text : "";
    return hashBytes(hash, value, strlen(value) + 1);
}

/**
 * Implementation notes for modelDataLayoutHash():
 * - The blocks first, in the order copyModelData() writes them, then the
 *   number of variables and every variable in the order of the table
 * - Everything that decides where a value lies in the model data and what it
 *   means: a variable moved to another offset, renamed, retyped or given to
 *   another block changes the hash, a new start value does not
 * - The blocks that came with the discrete states (the discrete states, their
 *   guesses and the sample clock) and with the event indicators (their
 *   reference domains) and with the algebraic variables are hashed only if
 *   the model has them, like copyModelData() appends them only then: a model
 *   without them keeps its hash, and FMU states it serialized before stay
 *   valid. VAR_ALGEBRAIC is the last role, so the roles of the other
 *   variables keep their numbers
 */
uint32_t modelDataLayoutHash(const modelDefinition* def)
{
    if (!def) {
        return 0;
    }

    uint32_t hash = FNV_OFFSET_BASIS;
    hash = hashNumber(hash, def->sizeOfParams);
    hash = hashNumber(hash, def->sizeOfInputs);
    hash = hashNumber(hash, def->sizeOfOutputs);
    hash = hashNumber(hash, def->numberOfStates);
    hash = hashNumber(hash, def->sizeOfInternals);
    hash = hashNumber(hash, def->sizeOfLocals);
    hash = hashNumber(hash, integratorStateSize(def));
    if (def->sizeOfDiscreteStates > 0) {
        hash = hashNumber(hash, def->sizeOfDiscreteStates);
    }
    if (sampleClockSize(def) > 0) {
        hash = hashNumber(hash, sampleClockSize(def));
    }
    if (eventReferenceSize(def) > 0) {
        hash = hashNumber(hash, def->numberOfEventIndicators);
    }
    if (algebraicDataSize(def) > 0) {
        hash = hashNumber(hash, def->numberOfAlgebraics);
    }

    hash = hashNumber(hash, def->numberOfVariables);
    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        hash = hashText(hash, variable->name);
        hash = hashNumber(hash, variable->type);
        hash = hashNumber(hash, variable->role);
        hash = hashNumber(hash, variable->offset);
        hash = hashNumber(hash, variable->size);
    }
    return hash;
}

/**
 * Implementation notes for saveModelData():
 * - The const is cast away only to share copyModelData() with
 *   restoreModelData(); the model is not modified when saving
 */
void saveModelData(const modelInstance* model, void* buffer)
{
    if (!model || !buffer) {
        return;
    }

    copyModelData((modelInstance*)model, buffer, true);
}

void restoreModelData(modelInstance* model, const void* buffer)
{
    if (!model || !buffer) {
        return;
    }

    copyModelData(model, (char*)buffer, false);
}

/* A bool whose bytes may hold anything: true if any byte is set. The bytes
   are read as unsigned char, so no bool with an invalid value is loaded */
static void normalizeBool(void* address)
{
    const unsigned char* bytes = address;
    bool isSet = false;
    for (size_t k = 0; k < sizeof(bool); k++) {
        isSet = isSet || bytes[k] != 0;
    }
    *(bool*)address = isSet;
}

/**
 * Implementation notes for normalizeModelData():
 * - Covers every bool and string that copyModelData() restores, except
 *   those in the internals and the state of the integrator. A bool discrete
 *   state also has its initial guess, at the same offset of
 *   discreteInitialGuess
 * - The flags of the sample clock and of the event indicators are restored
 *   only if the model has them, and so normalized under the same conditions
 * - Like modelSetString(), it writes only into a string of MODEL_STRING_SIZE
 *   bytes: a field of another size (e.g. a char*, which the build refuses)
 *   holds no text
 */
void normalizeModelData(modelInstance* model)
{
    if (!model) {
        return;
    }

    const modelDefinition* def = model->def;

    for (size_t k = 0; k < def->numberOfVariables; k++) {
        const modelVariable* variable = &def->variables[k];
        char* address = modelVariableAddress(model, k);
        if (variable->type == VAR_STRING && variable->size == MODEL_STRING_SIZE) {
            address[MODEL_STRING_SIZE - 1] = '\0';
        } else if (variable->type == VAR_BOOLEAN) {
            normalizeBool(address);
            if (variable->role == VAR_DISCRETE_STATE) {
                normalizeBool((char*)model->discreteInitialGuess + variable->offset);
            }
        }
    }

    normalizeBool(&model->hasInitialGuess);
    if (sampleClockSize(def) > 0) {
        normalizeBool(&model->hasSampleIndex);
    }
    if (eventReferenceSize(def) > 0) {
        for (size_t i = 0; i < def->numberOfEventIndicators; i++) {
            normalizeBool(&model->eventIndicatorReference[i]);
        }
        normalizeBool(&model->hasEventIndicatorReference);
    }
}

/**
 * Implementation notes for modelSetResourcePath():
 * - The new path is copied before the old one is freed, so path may be the
 *   current model->resourcePath
 * - Only a trailing '/' counts as separator on POSIX, where a backslash is
 *   an ordinary character of a file name
 */
bool modelSetResourcePath(modelInstance* model, const char* path)
{
    if (!model) {
        return false;
    }

    char* copy = NULL;
    if (path && path[0] != '\0') {
        size_t length = strlen(path);
        bool endsWithSeparator = path[length - 1] == '/';
#ifdef _WIN32
        endsWithSeparator = endsWithSeparator || path[length - 1] == '\\';
#endif
        copy = malloc(length + (endsWithSeparator ? 1 : 2));
        if (!copy) {
            free(model->resourcePath);
            model->resourcePath = NULL;
            return false;
        }
        memcpy(copy, path, length);
        if (!endsWithSeparator) {
            copy[length++] = '/';
        }
        copy[length] = '\0';
    }

    free(model->resourcePath);
    model->resourcePath = copy;
    return true;
}

#ifdef _WIN32
/**
 * Converts a UTF-8 text to UTF-16 for the wide-character API of Windows.
 * Returns a buffer to free(), or NULL if the text is not valid UTF-8 or
 * memory allocation fails.
 */
static wchar_t* toWide(const char* text)
{
    int length = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text, -1, NULL, 0);
    if (length <= 0) {
        return NULL;
    }

    wchar_t* wide = malloc((size_t)length * sizeof(wchar_t));
    if (wide && MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text, -1, wide, length) != length) {
        free(wide);
        wide = NULL;
    }
    return wide;
}
#endif

/**
 * Implementation notes for modelOpenFile():
 * - POSIX file systems take the path as bytes, so fopen() opens a UTF-8
 *   path as it is
 * - Windows interprets the path of fopen() in the local code page, so the
 *   path is converted to UTF-16 and opened with the wide-character API.
 *   _wfsopen() with _SH_DENYNO shares the file like fopen() does (unlike
 *   _wfopen_s()) and is not deprecated (unlike _wfopen())
 */
FILE* modelOpenFile(const char* path, const char* mode)
{
    if (!path || !mode) {
        return NULL;
    }

#ifdef _WIN32
    wchar_t* widePath = toWide(path);
    wchar_t* wideMode = toWide(mode);
    FILE* file = (widePath && wideMode) ? _wfsopen(widePath, wideMode, _SH_DENYNO) : NULL;
    free(widePath);
    free(wideMode);
    return file;
#else
    return fopen(path, mode);
#endif
}

/**
 * Implementation notes for freeModel():
 * - free(NULL) is safe, so blocks of size 0 need no special handling
 * - Order of freeing doesn't matter as there are no pointer dependencies
 * - Always frees the model instance itself last
 */
void freeModel(modelInstance* model)
{
    if (!model) {
        return;
    }

    /* Free all dynamically allocated members */
    free(model->params);
    free(model->inputs);
    free(model->outputs);
    free(model->locals);
    free(model->internals);
    free(model->states);
    free(model->stateDerivatives);
    free(model->initialGuess);
    free(model->stateNominals);
    free(model->scratch);
    free(model->jacobian);
    free(model->iterationMatrix);
    free(model->pivots);
    free(model->jacobianScratch);
    free(model->timeDerivative);
    free(model->integratorState);
    free(model->discreteStates);
    free(model->discreteInitialGuess);
    free(model->stepStart);
    free(model->eventIndicators);
    free(model->eventIndicatorsLeft);
    free(model->eventIndicatorsRight);
    free(model->eventStepStart);
    free(model->eventStepEnd);
    free(model->eventBracketEnd);
    free(model->eventIndicatorReference);
    free(model->algebraics);
    free(model->algebraicInitialGuess);
    free(model->algebraicNominals);
    free(model->algebraicResiduals);
    free(model->algebraicJacobian);
    free(model->algebraicPivots);
    free(model->algebraicScratch);
    free(model->massMatrix);
    free(model->massMatrixPivots);
    free(model->massMatrixDecomposition);
    free(model->massMatrixScratch);
    free(model->derivativeBase);
    free(model->inputDirection);
    free(model->outputDirectionalDerivative);
    free(model->resourcePath);

    /* Free the model instance itself */
    free(model);
}
