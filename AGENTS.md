# WoofWare.CorrectlyRoundedMath

Correctly rounded implementations of the `System.Math` and `System.MathF` libm functions, at binary64 and binary32, computed from integer arithmetic (`BigInteger` fixed point) alone.
`README.md` says what is guaranteed and how the evidence for it was gathered.

## About this file

This file holds only what applies across the repository.
Do not add inventories (of files, functions, tests) or anything else that grows as the codebase does: a file's purpose goes in its own docstring, and the library's contract goes in `README.md`.

## Build commands

```bash
# Build (uses Nix for reproducible environment)
nix develop --command dotnet build

# Run tests (run them in Release too: see "Signalling NaNs in tests" below)
nix develop --command dotnet test
nix develop --command dotnet test --configuration Release

# Run a single test (see "NUnit bugs" for rationale)
nix develop --command dotnet build && nix develop --command dotnet woofware.nunittestrunner WoofWare.CorrectlyRoundedMath.Test/bin/Debug/net11.0/WoofWare.CorrectlyRoundedMath.Test.dll --filter "FullyQualifiedName~TestSurface"

# Format F# code
nix develop --command dotnet fantomas .

# Format Nix code
nix develop --command alejandra .

# Run analyzers
./analyzers/run.sh

# Pack NuGet
nix develop --command dotnet pack --configuration Release

# Regenerate nix/deps.json after changing a package reference
nix build .#default.fetch-deps && ./result nix/deps.json
```

After a change to the public API, run the `Explicit` test `Update API surface` to rewrite `SurfaceBaseline.txt`, and review the diff.

### NUnit bugs

NUnit's filtering cannot match test names containing special characters such as spaces.
Instead of `dotnet test`, build and then run `woofware.nunittestrunner`, whose `--filter` takes the same syntax as `dotnet test` but parses it correctly.
(The most foolproof way to provide test names to it is by XML-encoding: e.g. `FullyQualifiedName="MyNamespace.MyTestsClass&lt;ParameterType1%2CParameterType2&gt;.MyTestMethod"`. The `~` query operator is also supported.)

## The contract

Every public function returns IEEE 754's answer, correctly rounded to nearest with ties to even, for every input, at its own width.
A binary32 function rounds once, straight to binary32; it never rounds to a double and narrows.

* There are no policy refusals. A `failwith` may only guard an internal invariant whose violation means the implementation is broken (for example a range reduction leaving a remainder outside its bound), and its message must name the input and say what broke.
* Where IEEE 754 or C17 Annex F leaves a choice open (the payload of a generated NaN, which NaN operand propagates), the choice is made once, stated in the function's docstring, and held to by a test.
* A claim of correct rounding is backed by an argument in the code (an error budget, or exactness) and by tests against an independent oracle, not by agreement with the host's libm, which is not correctly rounded.

## Tests

The tests use NUnit, FsCheck and FsUnitTyped.

* Prefer property-based tests with independent oracles (exact rational arithmetic, a different series, a published constant) to examples.
* The host `Math`/`MathF` is held to the special-case tables only where it agrees with IEEE 754; where libms legitimately differ, a test lists the permitted alternative for that row specifically rather than exempting it wholesale. CI runs on linux-x64 (glibc); local runs are often macOS/Arm.

### Signalling NaNs in tests

In Release, the JIT constant-folds `BitConverter.UInt32BitsToSingle` (or `Int32BitsToSingle`) of a constant, and a signalling NaN comes out of the fold quiet.
A table of special cases built that way silently stops testing its signalling rows in Release, while Debug runs still pass.
Build every float32 test value from its bits through `singleOfBitsUnfolded`, the `NoInlining` helper at the top of `TestCorrectlyRounded.fs`, and give every table with signalling rows, at either width, a guard test counting the signalling NaNs that survive.
`BitConverter.UInt64BitsToDouble` (or `Int64BitsToDouble`) of a constant keeps its signalling NaN on the .NET this was measured with, so the double tables call it directly, and their guards fail if that changes.
Run the suite in both Debug and Release.

## Code style

* Warnings are treated as errors (`TreatWarningsAsErrors`); F# formatting is Fantomas's (config in `.editorconfig`).
* Functions should be fully type-annotated, to give the most helpful error messages on type mismatches.
* Prefer to fully-qualify discriminated union cases in `match` statements, and always fully-qualify enum cases.
* A docstring holds only what a caller needs. Reasoning about the implementation goes in an inline comment.
* A measurement (a count, a timing, a libm's observed behaviour) may go in an inline comment or in `README.md`, but never in a docstring. When a change makes a comment false, correct it or delete it in that change.
* No backward-looking or review-focused narrative comments: don't describe what the code used to look like, or alternatives that were not taken.
* Avoid the words "load-bearing" and "seam"; say specifically what you mean.
