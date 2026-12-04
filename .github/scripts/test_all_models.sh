#!/usr/bin/env bash
# Builds and tests every model with "csfmu test", as CI does; arguments are
# passed on to pytest.
#
#   bash .github/scripts/test_all_models.sh [<pytest args>...]
#
# A failing model does not stop the loop, so one run reports all of them.
# After a failed "csfmu test" the model is built once more with the build
# tool's keep-going flag (Ninja: -k 0, Make: -k): the build stops at the first
# broken file, and this lists every compile error of the model, not only the
# first one. If the build succeeded and a test failed, that build has nothing
# to do. The script fails at the end and names every failed model.
#
# The build tool is the generator CMake uses: Ninja if CMAKE_GENERATOR starts
# with Ninja, otherwise Make (the default on Linux and macOS).

set -u

case "${CMAKE_GENERATOR:-}" in
    Ninja*) keep_going=(-k 0) ;;
    *)      keep_going=(-k) ;;
esac

failed=()
for model in $(uv run csfmu list | tr -d '\r'); do
    echo "::group::$model"
    if ! uv run csfmu test "$model" -- "$@"; then
        failed+=("$model")
        echo "::error::csfmu test $model failed; building it again past the first error"
        cmake --build "build/$model" -- "${keep_going[@]}" || true
    fi
    echo "::endgroup::"
done

if [ "${#failed[@]}" -gt 0 ]; then
    echo "::error::failed models: ${failed[*]}"
    exit 1
fi
