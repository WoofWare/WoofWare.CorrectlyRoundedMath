# WoofWare.CorrectlyRoundedMath

[![NuGet version](https://img.shields.io/nuget/v/WoofWare.CorrectlyRoundedMath.svg?style=flat-square)](https://www.nuget.org/packages/WoofWare.CorrectlyRoundedMath)
[![GitHub Actions status](https://github.com/WoofWare/WoofWare.CorrectlyRoundedMath/actions/workflows/ci.yaml/badge.svg)](https://github.com/WoofWare/WoofWare.CorrectlyRoundedMath/actions?query=branch%3Amain)
[![License file](https://img.shields.io/github/license/WoofWare/WoofWare.CorrectlyRoundedMath)](./LICENSE.md)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="logos/dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="logos/light.svg">
  <img alt="Project logo: minimalistic face of a cartoon Shiba Inu, its eyes an approximately-equals sign and an equals sign." src="logos/light.svg" width="300">
</picture>

Correctly rounded implementations of various functions in the `System.Math` and `System.MathF` .NET classes, with 64-bit and 32-bit versions.

The functions were written for [WoofWare.PawPrint](https://github.com/WoofWare/WoofWare.PawPrint), a deterministic .NET runtime, which requires a host-independent implementation of all of `System.Math`.
In particular, the C standard permits discrepancies in the final bit of functions like `sin`, and in practice glibc and Apple's libm do disagree; PawPrint needs a single answer.

WoofWare.CorrectlyRoundedMath has no dependencies beyond `System`, `System.Numerics`, and `FSharp.Core`.

## Usage

```fsharp
open WoofWare.CorrectlyRoundedMath

CorrectlyRounded.pow 43316015625.0 1.5 // 9015145751953124.0: the exact tie of 208125^3 is rounded to even
CorrectlyRounded.sinSingle 0.0035f
CorrectlyRounded.fusedMultiplyAddSingle 1.0f 2.0f 3.0f
```

Every function is in the `CorrectlyRounded` module.
A binary64 function has the name of its `Math` counterpart in lower camel case (`sin`, `atan2`, `fusedMultiplyAdd`), and its binary32 counterpart has `Single` on the end (`sinSingle`, `atan2Single`, `fusedMultiplyAddSingle`).
The set is `pow`, `exp`, `log`, `log2`, `log10`, `sqrt`, `cbrt`, `sin`, `cos`, `tan`, `sinCos`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `fusedMultiplyAdd`, `ceiling`, `floor` and `truncate`, each at both widths, and `round` at binary64.

## What is guaranteed

The value is:

* **Correctly rounded.** Each function returns the value of its format nearest to the exact mathematical result, breaking ties to even (IEEE 754's roundTiesToEven), including where the result underflows into the subnormals or overflows.
* **Independently correct at both widths.** A binary32 function rounds the exact value once, straight to binary32. It never computes a correctly rounded double and narrows *that* (which would round twice, so could be out by 1ulp wherever the correctly rounded double lands exactly on a binary32 midpoint, e.g. `atan2Single` at y = `0x1.fd2c58p+21`, x = `0x1.15d804p+23`).
* **A pure function of the arguments.** Nothing reads the host: not its libm, not its rounding mode, not how its CPU converts a NaN between widths. The same arguments give the same bits on every machine. (There's a currently outstanding issue tracking the fact that some operations can be broken if certain hardware flags are set, e.g. `FPCR.FZ` on Arm, `MXCSR.FTZ`/`DAZ` on x86. Even normal results can be broken this way, e.g. sin(2^-1000). .NET itself assumes those flags are off.)
* **Defined everywhere.** Every function returns IEEE 754's answer for every input, NaNs and infinities included. The library throws only if an internal invariant breaks, which would be a bug in WoofWare.CorrectlyRoundedMath.

### Spec conformance

Obviously I am a good boy and Don't Have Access to IEEE 754-2019 or the final C17 standard, but see the [working draft of C11](https://www.open-std.org/jtc1/sc22/wg14/www/docs/n1570.pdf).

C11 does not define the behaviour of signalling NaNs (`F.2.1`), which is helpful.
See the later section on NaNs for a precise description of what we do with NaNs.

Some operations are exactly specified, and we follow them:

* `sqrt` (F.10.4.5)
* `fma`, the floating multiply-add (F.10.10)
* `ceiling`, `floor`, `truncate`.

We use the roundToIntegralTiesToEven operation (C's `rint`) to define `round`, not C's `round`.
So for example `ceiling -0.5 == round -0.5`, both being equal to negative zero.

Odd functions are exactly odd (`sin`, `tan`, `asin`, `atan`, `sinh`, `tanh`, `asinh`, `atanh`, `cbrt`) and even functions are exactly even (`cos`, `cosh`).

### Special cases

The spec mandates a large number of "special cases", such as:

* `pow(x, ±0)` is 1 for any `x`, even a quiet NaN (`F.10.4.4` paragraph 1)
* `log(±0)` is `-infinity` (`F.10.3.7` paragraph 1)

We follow those.
See the docstrings of each function for more special cases.

### NaNs

IEEE 754 leaves several choices about NaNs to the implementation, and real platforms make them differently.
This library makes them as follows:

* If there is just one NaN argument to a function, and it's signalling, then it comes back quieted, with the same sign and payload. (Note that this overrides the "Special cases" section above, which defines behaviour only for *quiet* NaN. For example, `pow(sNaN, 0) = NaN` rather than the `1` you'd get for a quiet NaN input.)
* If there is just one NaN argument to a function, and it's quiet, then either it comes back as a specified special case (see the "Special cases" section) or you get the same NaN back.
* If there is more than one NaN argument to a function, return the first signalling NaN in argument order but quieted, and otherwise the first NaN.

A generated NaN from a domain error such as `log -1.0`, `sqrt -1.0` or `cos infinity`, or an invalid `fusedMultiplyAdd` such as `infinity * 0 + 1`, is the positive quiet NaN (`0x7FF8000000000000`, or `0x7FC00000` at binary32).
(x86 hardware would produce the negative one; Arm the positive one.)

## Performance

These functions do all their work in `BigInteger` fixed point, hundreds of bits wide, and are correspondingly slow: thousands of times slower than the host's libm, and allocating kilobytes per call.
Use them where the answer must not depend on the machine, not in an inner loop.

Measured with BenchmarkDotNet 0.15.6 (`WoofWare.CorrectlyRoundedMath.Benchmarks`, in process), on an Apple M5 Max under .NET 11.0.0 on macOS, as the mean time per call over 64 fixed arguments: `sin` and `exp` in [-10, 10), `log` in [2^-10, 2^10) spread evenly over the exponent, and `pow` with `x` from that range and `y` in [-8, 8).

| Function | This library | Host `Math` / `MathF` | Allocated per call |
|---|--:|--:|--:|
| `sin` | 9,531 ns | 4.8 ns | 7.6 KiB |
| `sinSingle` | 9,418 ns | 3.9 ns | 7.5 KiB |
| `exp` | 16,403 ns | 4.1 ns | 11.0 KiB |
| `expSingle` | 16,370 ns | 2.6 ns | 10.9 KiB |
| `log` | 13,368 ns | 3.7 ns | 8.5 KiB |
| `logSingle` | 13,291 ns | 3.3 ns | 8.5 KiB |
| `pow` | 30,441 ns | 9.5 ns | 19.0 KiB |
| `powSingle` | 30,319 ns | 6.2 ns | 18.9 KiB |

A binary32 function costs as much as its binary64 counterpart, because it computes the same unrounded value as the binary64 function and only rounds it differently.

## How the correctness is established

Some functions are easy: we can compute exactly in rational arithmetic the correctly rounded value (rounding to even in the case of a tie).
For example, for `sqrt` we compute exactly whether the output has landed on a midpoint, and which side it's on if not.

Sometimes we can't do this in general, but we can do it for specific inputs (e.g. `log10`, which is exact for powers of 10).

The transcendental functions are hard.
Each function has a mathematically determined error bound which you can find in comments in its implementation.
On its own, though, that's not enough: what if our computed answer lies within that error bound of a midpoint between two floats, so that our bound is not enough to tell us which direction it should round in?
For the transcendental functions, the [Lindemann-Weierstrass theorem](https://en.wikipedia.org/wiki/Lindemann%E2%80%93Weierstrass_theorem) establishes that no arguments are ever sent to exact midpoints, but we still need to know which *side* of the midpoint the result lands on, so that we can round it correctly.
The [table-maker's dilemma](https://en.wikipedia.org/wiki/Rounding#Table-maker's_dilemma) is the observation that in general, it's unknown how much extra precision is required to correctly round a transcendental function.

[MPFR](https://www.mpfr.org/) has done a lot of correctness-defining work for us, though we don't use it in the final product.
For some functions, we used MPFR to perform systematic searches of every argument: these searches found the nearest approach of those functions to a midpoint, which was about 2^-34 ulp.
This is easily big enough to fall outside our error bound and prove our algorithm correct.

For other float32 functions like `expSingle`, and for float64, our argument for correct rounding rests on heuristic estimates (see the docstrings of each individual function) of the form "the expected number of inputs which are sent to a value too close to its midpoint is at most 2^-73".

The upshot is that these functions are proved correct:

* sqrt, cbrt, fusedMultiplyAdd (by number-theoretic arguments)
* ceiling, floor, truncate, round (these are exact by construction)
* sinSingle, cosSingle, tanhSingle, logSingle, log10Single (by error-bounding and then exhaustive search)

These functions have an error bound but only strong heuristic evidence for correctness:

* exp, log, log10, log2, sin, sinh, cos, cosh, tan, tanh, atan, atan2, asin, acos, asinh, 64-bit acosh and atanh, and those 32-bit versions which aren't listed in "proved correct"

These functions have only an error bound, with no heuristic:

* powSingle (which additionally has lots of systematic searches), pow

### Tests

The test suite checks each function against independent oracles rather than against the host's libm.

Test oracles:

* exact rational arithmetic, wherever the result can be decided exactly (`sqrt`, `cbrt`, `fusedMultiplyAdd`, the integer roundings, exact powers);
* comparisons that decide which side of a midpoint the true value lies on by a different computation from the one under test (for instance, placing a candidate's logarithm against an exponential series rather than evaluating the logarithm), at random arguments, across the whole exponent range, and at the special arguments: near each binade's closest approach to a multiple of pi/2, near 1, near the overflow and underflow thresholds;
* the special-case tables of C11's Annex F, bit for bit, NaN payloads and signs of zeros included.

We also include specific tests for:

* the 32-bit failure mode where the correctly rounded 64-bit result is itself a binary32 midpoint which has to be rounded correctly (i.e. cases where you get the wrong answer by doing the 64-bit computation and then rounding to 32 bits).
* the nearest approaches to a midpoint that we found by searching systematically with MPFR.

### Testing against .NET itself

The host's `Math` and `MathF` appear only in sanity checks: agreement to within a few ulps on random arguments, and exact agreement on the special cases except at the rows where a named libm is known to answer differently and the standard permits it.

### Comparison with platform libm

Neither glibc's nor Apple's libm rounds the transcendental functions correctly.
They are observed to disagree with each other and with this library in the last bit.
That is permitted: C leaves the accuracy of `<math.h>` implementation-defined (C17 5.2.4.2.2), and IEEE 754-2019 only *recommends* the correctly rounded operations of clause 9.2 rather than requiring them.

Measured against [MPFR](https://www.mpfr.org/), for instance:

* glibc's `sinf` (2.40 and 2.44, on x86-64) is 1ulp out on about 14.7 million of the 2.1 billion positive finite float32s, and macOS/Arm's on about 173 million;
* glibc's `cbrt` (2.40 and 2.44) does not give exactly 3 as the cube root of 27;
* on macOS/Arm, `Math.Pow(43316015625.0, 1.5)`, the exact tie 208125^3, comes back as `9015145751953126.0`, which was rounded *away* from even rather than towards even.

## Licence

WoofWare.CorrectlyRoundedMath is licenced to you under the MIT licence; see [LICENSE.md](./LICENSE.md).
