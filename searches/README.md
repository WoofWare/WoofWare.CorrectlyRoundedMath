# Searches

The library proves what it can, and the comments in `CorrectlyRounded.fs` say which results are proved. Some facts in those comments and in the tests are not proved; they were found by running the programs here, which compare against [MPFR](https://www.mpfr.org/):

* how near a function's value at a float32 comes to a binary32 rounding boundary (the table maker's dilemma);
* the float32s at which narrowing the correctly rounded binary64 answer gives the wrong binary32 one;
* what real C libraries return, which some tests' tables of host behaviour record.

Nothing here is part of the library or its tests.

## Running a search

Each directory holds one function's programs and a `modes.nix`, which names each way of running them: the source file, any extra compiler flags, and the command line. `run.nix` compiles a mode against MPFR, with `args.h` beside it, which parses the probes' arguments, and runs it inside a Nix build. It compiles with `-ffp-contract=off`, so that a multiply and an add round twice on arm64 as on x86-64, and a seed draws the same arguments on each:

```bash
nix build -f searches/run.nix --argstr search sin --argstr mode hard --print-out-paths
```

The output is a store path whose last line gives the run's wall-clock seconds. Nix caches it, so building the same mode again returns the same path without running anything. To run it again, pass `--argstr fresh <any new value>`, which makes a new derivation. `--rebuild` does not work here: it asks Nix to check that a second run gives the same bytes, and these outputs differ from run to run in their order and their timing.

* `--argstr system x86_64-linux` (or `aarch64-linux`) runs on Linux, which from macOS needs a remote or emulated Linux builder.
* `--argstr nixpkgs <revision>` picks the nixpkgs, and so the glibc, a Linux run links. The default, `aa994752b26810444f71141fd14eb427c0748824`, has glibc 2.44 and MPFR 4.2.2; `50ab793786d9de88ee30ec4e4c24fb4236fc2674`, the final nixos-24.11, has glibc 2.40 and MPFR 4.2.1. On macOS the libm is the operating system's, whichever nixpkgs is chosen.

Many modes fork several workers, which share standard output a line at a time, so lines come out in a different order on each run: sort before comparing two runs. Where a directory has a `recorded/`, it holds outputs of its modes as committed here, named `<mode>.<system>.txt`, with `.glibc-2.40` before `.txt` for the older nixpkgs.

Most modes print two kinds of thing at once. The search part depends only on MPFR, so any platform gives the same answer. The measurement part calls the C library's own function, so its answer depends on the platform. The tests' comments that say a C library was "measured" come from these measurement parts, run on aarch64-darwin, and on x86_64-linux with both glibcs.

## What each mode does

In what follows, a *midpoint* is a binary32 midpoint (the point halfway between two adjacent float32s), and a *witness* is a float32 at which narrowing the correctly rounded binary64 answer to binary32 gives a different float32 from rounding the exact value once. A witness's double is exactly a midpoint, and narrowing it ties to even on the wrong side. Every `float` mode reports the midpoints and witnesses it meets; it also measures the C library's single-precision function on the same float32s. A `special` mode prints the C library's answers at the special cases beside MPFR's. A `double` mode measures the C library's double-precision function on pseudorandom doubles.

### The exhaustive searches behind the binary32 proofs

`sinSingle`, `cosSingle`, `tanhSingle`, `logSingle` and `log10Single` are correctly rounded because their unrounded value is far closer to the truth than any float32's value comes to a midpoint. The `hard` modes measured how close that is:

| Search | Mode | What it does |
| --- | --- | --- |
| `sin` | `hard` | The sine of every positive normal float32 at 120 bits; prints each within 2^-26 binary32 ulp of a midpoint. |
| `cos` | `hard` | The same for the cosine of every non-negative finite float32. |
| `tanh` | `hard` | The same for tanh of every non-negative finite float32. |
| `tanh` | `hard24` | tanh of every float32 in [2^-13, 10), printing each within 2^-24 ulp. |
| `tanh` | `thresholds` | The least float32 whose correctly rounded tanh is not the argument itself, and the least whose tanh is 1. |
| `log` | `hard` | The logarithm of every positive finite float32 at 160 bits; prints each within 2^-24 ulp of a midpoint. |
| `log10` | `hard` | The same for the decimal logarithm. |

The comments in those functions quote the results: for the sine and cosine, 41 float32s within 2^-26 ulp; for tanh, 15 within 2^-24 ulp in [2^-13, 10) and only one within 2^-26 ulp anywhere; for the logarithms, 266 and 237 within 2^-24 ulp, of which 18 and 17 lie within 2^-28 ulp. The tests named `... is correctly rounded at every float32 whose ... lies within ...` hold the lists: every float32 the sine, cosine and tanh searches found, and for the logarithms the 18 and 17 within 2^-28 ulp.

`sweep/sweep.fsx` checks the library itself, rather than the mathematics, on every finite float32. It compares each answer bit for bit with MPFR's correctly rounded binary32 answer (where MPFR's is a NaN, any NaN passes). The `tanhSingle` comment cites a run of it. To run it:

```bash
nix develop -c dotnet build -c Release WoofWare.CorrectlyRoundedMath/WoofWare.CorrectlyRoundedMath.fsproj
export MPFR_LIBRARY=$(nix build --no-link --print-out-paths github:NixOS/nixpkgs/aa994752b26810444f71141fd14eb427c0748824#mpfr.out)/lib/libmpfr.dylib
nix develop -c dotnet fsi --optimize+ searches/sweep/sweep.fsx tanhSingle 8
```

Run it with no arguments for the list of functions it knows. On Linux the library is `libmpfr.so`. It exits non-zero on any mismatch.

### Double rounding at binary32

The `float` mode of each of `sin`, `cos`, `tan`, `sinh`, `cosh`, `atan`, `asin`, `acos`, `asinh`, `acosh`, `atanh`, `cbrt`, `log` and `log10` runs MPFR's binary64 answer for every float32 in the function's domain. It prints every midpoint and every witness it finds. The tests named `...Single rounds once ...` and `...Single is correctly rounded at the ... float32s whose correctly rounded double ... is a binary32 midpoint` hold what these found. `atanhSingle`'s and `cbrtSingle`'s comments say that the search found no midpoints for those two functions. `tan`'s `float` mode reports one midpoint without printing it. `tan`'s `midpoints` mode prints it: that mode repeats the search on the one residue class of bit patterns, modulo 8, in which `float` met it.

`atan2` has two arguments, so its search cannot be exhaustive. `cfsearch` draws random midpoints M in (0, pi), and it takes the float32 pairs whose ratio comes nearest tan M from the continued fraction of tan M. `float` draws four billion pairs of finite float32s. A twelfth of them are uniformly random bit patterns. The rest fall evenly into eleven bands of the difference between the two arguments' binary exponents, the bands at which `atan2` changes behaviour (`bands32` in `atan2/probe.c`); within its band, a pair's exponents are uniform, its significands uniformly random bits, and its signs random. The test `atan2Single rounds once at float32 pairs where narrowing the correctly rounded double atan2 is wrong` takes its cases from both.

`fusedMultiplyAdd`'s `dround` draws fifty million triples of float32s from eight regions, each equally often, after the seven of the tests' `genFmaCase` but not drawn exactly as it draws them: two regions of arbitrary operands where `genFmaCase` has one, and near-tie products whose operands' significand lengths vary where `genFmaCase` fixes their sum. It prints the triples at which narrowing the correctly rounded double gives the wrong float32; the test `fusedMultiplyAddSingle rounds once where narrowing the double would round twice` holds some of them.

### pow

`powSingle`'s two arguments give 2^64 pairs, too many to search. Its comment lists the families searched instead, with MPFR at 300 bits. These are `pow`'s `search-int`, `search-dyadic`, `search-pow2`, `search-near1`, `search-inrange` and `search-uniform` modes. Together they cover about 360 billion pairs. `pow/check.fsx` reads their output and checks `powSingle` on every pair whose answer MPFR gave: the `near`, `witness`, `exactmid` and `sample` lines, and the `mid` lines of the `midpoints` mode. It does not read the `host` lines, which report where the host's `powf` disagreed, against a reference that may be the host's own narrowed double:

```bash
nix develop -c dotnet fsi searches/pow/check.fsx <output of a search mode>...
```

The tests `powSingle is correctly rounded where narrowing pow's double is not` and `powSingle is correctly rounded at the nearest misses of a binary32 midpoint found` hold what these searches found.

`midpoints` enumerates every pair whose exact `x^y` is a binary32 midpoint, independently of the tests' own enumeration, whose counts by class the test `powSingle rounds every exact binary32 midpoint to even` pins. `representable` checks the C library is exact wherever `x^y` is a float32. `pairs` gives the C library's and MPFR's answers on the pairs in `pairs-input.txt`, NaN rows of the binary32 special-case table. The `midpoints64-*` modes run `midpoints64.c`, which measures the C library's double-precision `pow` where the exact result is a binary64 midpoint, with exact integer arithmetic as the reference.

### Argument reduction

`sin`'s `reduce` mode finds, for every positive float32 from pi/4 up, the distance to the nearest non-zero multiple of pi/2. The least distance, about 2^-29.21 at 16367173 * 2^72, is what `sinSingle`'s and `cosSingle`'s comments quote. The test `no float32 from 1/2 up is nearer a non-zero multiple of pi/2 than 16367173 * 2^72, about 2^-29.21 away` finds it again.

### Measurements of C libraries

The other modes measure C libraries, and the tests' comments that say "measured" quote them:

* every `special`, `double` and `float` mode, as above;
* `cbrt`'s `doublebig`, a longer `double` run, and `sticky`, which lists the subnormal doubles at which an integer cube root carried to 64 guard bits reads exactly a binary64 midpoint with a non-zero remainder (the test `cbrt is correctly rounded where its value is within 2^-64 above a midpoint`);
* `log2`'s `pow2`, which checks the C library's `log2` and `log2f` at every power of two;
* `fusedMultiplyAdd`'s `forms` (x86-64 only), which shows which NaN each encoding of x86's `vfmadd` returns when several operands are NaN;
* `sinCos`, which compares the C library's combined sine-and-cosine with its separate `sin` and `cos` (CoreCLR's `SinCos` calls the combined one);
* `pinned`'s `points`, which evaluates the C library at each argument where a comment says some libm misses, beside MPFR's answer, since the random `double` modes need not meet those arguments;
* `roundings`' `all`, which checks the C library's `sqrtf`, `ceilf`, `floorf`, `truncf`, `rintf` and `modff` against exact references on every float32 bit pattern.
