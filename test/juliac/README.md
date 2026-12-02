# JuliaC compile-compatibility harness

Checks that a representative set of in-place (`!`) methods compiles with
[JuliaC](https://github.com/JuliaLang/JuliaC.jl) under `--trim=safe`, with concrete and
mixed Float32/Float64 element types. It is a test harness, not a supported C API: the
symbols and their signatures may change between releases.

| Path | Purpose |
|---|---|
| `Project.toml` | Compiled environment: ADRIAIndicators from the repository root |
| `tools/Project.toml` | Build tooling (JuliaC), kept out of the compiled environment |
| `src/ADRIAIndicatorsC.jl` | `@ccallable` wrappers; entry file of the shared library |
| `src/app.jl` | `@main` executable that calls every wrapper and prints the results |
| `src/synthetic.jl` | Deterministic inputs shared by the executable and its smoke test |
| `test/smoke_exe.jl` | Runs the executable and compares its output with plain Julia |
| `test/smoke_lib.py` | Calls the shared library through Python `ctypes` |

## Building

Requires Julia 1.12, a C compiler (`cc`/`gcc`) and, for `--lib`, `python3`. Tested on
Linux only.

```bash
bash test/juliac/build.sh                     # uses `julia` from PATH
JULIA="julia +1.12" bash test/juliac/build.sh # a juliaup channel
bash test/juliac/build.sh --lib               # also the shared library (local only)
```

The script can be run from any directory. It resolves and instantiates both environments,
builds `build/bin/adria_smoke` (the trimmed executable, bundled with the Julia runtime in
`test/juliac/build/`) and runs `smoke_exe.jl`.

With `--lib` it then also builds `build/lib/libadriaindicators.so` and `build/abi.json`
(the exported symbols and their argument types) and runs `smoke_lib.py`. CI builds the
executable only, which calls the same wrappers.

It exits nonzero if a build or a test fails.

CI (`.github/workflows/juliac.yml`) runs the script on pull requests that change `src/`,
weekly and on demand. It is not a required check.

## Wrapper conventions

Arrays are column-major: pass Fortran-ordered buffers (`numpy.asfortranarray`) or reverse
the dimensions. Dimensions are `Int64`; masks and flags are `UInt8` (0 or 1). Each wrapper
returns `0` on success, `1` if a dimension is not positive, and `2` if the package threw
(for example on an invalid `location_dim`). Exceptions never reach the caller.

From `ctypes`, always set `argtypes`: without them, Python integers are passed as 32-bit
C ints and the `Int64` dimensions are read incorrectly.

## Smoke tests

- `smoke_exe.jl` runs `adria_smoke` and, for every printed series, compares the values with
  the same package call in plain Julia (`rtol` 1e-12 for Float64 outputs, 1e-5 for Float32
  outputs). It also checks each call's return code, including the two error paths. A
  missing, unknown or malformed series, or a nonzero exit from the executable, fails the
  test; the mismatches are printed either way.
- `smoke_lib.py` (standard library only) calls all six symbols with Fortran-ordered
  buffers and compares them with references computed in pure Python, plus both error
  codes.

Both tests run the scenario metric with asymmetric flags, so swapped flags are detected, and
the reef condition index inputs sit at and just below every level 2 to 5 threshold of each
criterion.

## Reading trim verifier errors

When something on the compiled path is not statically resolvable, the build fails with
numbered `Verifier error #k: unresolved call from statement ...` entries, each followed by
a stack of frames, and then `ERROR: Failed to compile`. Pass `--verbose` to JuliaC to see
the underlying commands.

1. Find the innermost frame in `ADRIAIndicators/src`; frames below it are Base internals
   reached from that call.
2. Reproduce in a normal session with the wrapper's concrete argument types using
   `@code_warntype`. Look for `Any`, abstract element types or a missing static parameter.
3. Common causes: splatting or `Tuple()` of a `Vector`; unexported names reached through
   `using .Module`; branches that return different array types; `show`/`string` of
   non-trivial values on error paths; printing to `stdout` instead of `Core.stdout`;
   closures capturing abstractly typed variables; abstract struct fields.
4. Fix it in `src` and add a test for the same signature to
   `test/test_numeric_types.jl` (an allocation or `@inferred` check), so the regression is
   caught without JuliaC.

If errors hide each other, `--trim=unsafe-warn` reports them as warnings and still
produces a binary.

## Adding a wrapper

1. Add a `Base.@ccallable` function with concrete argument types and a `::Cint` return to
   `src/ADRIAIndicatorsC.jl`, with its body in `_guarded(dims...) do ... end`. Share a
   generic helper between eltype variants, as `_relative_taxa_cover` does.
2. Call it from `src/app.jl` and add the expected series and status to
   `test/smoke_exe.jl`.
3. Bind it in `test/smoke_lib.py` with full `argtypes` and add a reference.
4. Run `build.sh --lib`, and check that `build/abi.json` lists the new symbol.
