#!/usr/bin/env bash
# Build the trimmed smoke executable and run its smoke test. With --lib, also build the
# shared library and run its ctypes smoke test.
#
#     bash test/juliac/build.sh                      # uses `julia` from PATH
#     JULIA="julia +1.12" bash test/juliac/build.sh  # e.g. a juliaup channel
#     bash test/juliac/build.sh --lib                # also the shared library
set -euo pipefail

lib=false
for arg in "$@"; do
    case "$arg" in
        --lib) lib=true ;;
        *) echo "usage: $0 [--lib]" >&2; exit 2 ;;
    esac
done

cd "$(dirname "$0")"

# Split JULIA on whitespace so a launcher with arguments (juliaup's `+channel`) works.
read -r -a julia <<<"${JULIA:-julia}"
juliac=("${julia[@]}" --project=tools -e 'using JuliaC; JuliaC.main(ARGS)' --)

"${julia[@]}" --version
# Pkg.resolve does not install a registry into an empty depot (e.g. a cold CI cache).
"${julia[@]}" -e 'using Pkg: Registry
    isempty(Registry.reachable_registries()) && Registry.add()'
# The manifests are not tracked. Resolve first so one left by another Julia version is
# updated rather than reused.
for env in tools .; do
    "${julia[@]}" --project="$env" -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
done

# Start from an empty bundle: an earlier build, possibly for another Julia version, would
# leave its runtime libraries behind.
rm -rf build

"${juliac[@]}" --output-exe adria_smoke --project . --bundle build \
    --trim=safe --experimental src/app.jl
"${julia[@]}" --project=. test/smoke_exe.jl build/bin/adria_smoke

if $lib; then
    "${juliac[@]}" --output-lib build/libadriaindicators --project . --bundle build \
        --compile-ccallable --trim=safe --experimental --export-abi build/abi.json \
        src/ADRIAIndicatorsC.jl
    python3 -I test/smoke_lib.py build/lib/libadriaindicators.so
fi
