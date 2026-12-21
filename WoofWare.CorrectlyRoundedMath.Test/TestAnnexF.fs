namespace WoofWare.CorrectlyRoundedMath.Test

open System
open System.Reflection
open Microsoft.FSharp.Quotations
open NUnit.Framework
open WoofWare.CorrectlyRoundedMath

/// Every special case C17 Annex F.10 (N2176, the C17 final draft) states for a function this library implements, each
/// held as a rule over a sweep of arguments at both widths, together with F.10's rules for NaN arguments.
[<TestFixture>]
[<Parallelizable(ParallelScope.All)>]
module TestAnnexF =

    [<RequireQualifiedAccess>]
    type Width =
        | Binary64
        | Binary32

    /// An argument or result: its value as a double (exact for every float32 that is not a NaN), and its bits in its
    /// own format.
    [<Struct>]
    type Value =
        {
            AsDouble : float
            Bits : uint64
            IsNaN : bool
            /// A NaN whose quiet bit, the most significant bit of its significand field, is set.
            IsQuietNaN : bool
        }

    let private ofDouble (x : float) : Value =
        {
            AsDouble = x
            Bits = BitConverter.DoubleToUInt64Bits x
            IsNaN = Double.IsNaN x
            IsQuietNaN =
                Double.IsNaN x
                && (BitConverter.DoubleToUInt64Bits x &&& 0x0008_0000_0000_0000UL) <> 0UL
        }

    let private ofSingle (x : float32) : Value =
        {
            AsDouble = (if Single.IsNaN x then nan else float x)
            Bits = uint64 (BitConverter.SingleToUInt32Bits x)
            IsNaN = Single.IsNaN x
            IsQuietNaN = Single.IsNaN x && (BitConverter.SingleToUInt32Bits x &&& 0x0040_0000u) <> 0u
        }

    let private toDouble (v : Value) : float = BitConverter.UInt64BitsToDouble v.Bits

    let private toSingle (v : Value) : float32 =
        TestCorrectlyRounded.singleOfBitsUnfolded (uint32 v.Bits)

    let private show (width : Width) (v : Value) : string =
        match width with
        | Width.Binary64 -> sprintf "%s (bits %016x)" (v.AsDouble.ToString "R") v.Bits
        | Width.Binary32 -> sprintf "%s (bits %08x)" (v.AsDouble.ToString "R") v.Bits

    /// One of this library's public functions, as an implementation of a C function at one width.
    type private Implementation =
        {
            /// The library function's name, and for `sinCos` which of its results this is.
            Label : string
            /// The library function's name.
            Method : string
            Width : Width
            Arity : int
            Call : Value[] -> Value
        }

    let private unary64 (label : string) (method : string) (f : float -> float) : Implementation =
        {
            Label = label
            Method = method
            Width = Width.Binary64
            Arity = 1
            Call = fun args -> ofDouble (f (toDouble args.[0]))
        }

    let private unary32 (label : string) (method : string) (f : float32 -> float32) : Implementation =
        {
            Label = label
            Method = method
            Width = Width.Binary32
            Arity = 1
            Call = fun args -> ofSingle (f (toSingle args.[0]))
        }

    let private binary64 (method : string) (f : float -> float -> float) : Implementation =
        {
            Label = method
            Method = method
            Width = Width.Binary64
            Arity = 2
            Call = fun args -> ofDouble (f (toDouble args.[0]) (toDouble args.[1]))
        }

    let private binary32 (method : string) (f : float32 -> float32 -> float32) : Implementation =
        {
            Label = method
            Method = method
            Width = Width.Binary32
            Arity = 2
            Call = fun args -> ofSingle (f (toSingle args.[0]) (toSingle args.[1]))
        }

    /// Each C function F.10 specifies that this library implements, with the library functions implementing it.
    let private implementations : Map<string, Implementation list> =
        let u64 (method : string) (f : float -> float) = unary64 method method f
        let u32 (method : string) (f : float32 -> float32) = unary32 method method f

        Map.ofList
            [
                "acos",
                [
                    u64 "acos" CorrectlyRounded.acos
                    u32 "acosSingle" CorrectlyRounded.acosSingle
                ]
                "asin",
                [
                    u64 "asin" CorrectlyRounded.asin
                    u32 "asinSingle" CorrectlyRounded.asinSingle
                ]
                "atan",
                [
                    u64 "atan" CorrectlyRounded.atan
                    u32 "atanSingle" CorrectlyRounded.atanSingle
                ]
                "atan2",
                [
                    binary64 "atan2" CorrectlyRounded.atan2
                    binary32 "atan2Single" CorrectlyRounded.atan2Single
                ]
                "cos",
                [
                    u64 "cos" CorrectlyRounded.cos
                    unary64 "sinCos (cosine)" "sinCos" (fun x -> snd (CorrectlyRounded.sinCos x))
                    u32 "cosSingle" CorrectlyRounded.cosSingle
                    unary32 "sinCosSingle (cosine)" "sinCosSingle" (fun x -> snd (CorrectlyRounded.sinCosSingle x))
                ]
                "sin",
                [
                    u64 "sin" CorrectlyRounded.sin
                    unary64 "sinCos (sine)" "sinCos" (fun x -> fst (CorrectlyRounded.sinCos x))
                    u32 "sinSingle" CorrectlyRounded.sinSingle
                    unary32 "sinCosSingle (sine)" "sinCosSingle" (fun x -> fst (CorrectlyRounded.sinCosSingle x))
                ]
                "tan", [ u64 "tan" CorrectlyRounded.tan ; u32 "tanSingle" CorrectlyRounded.tanSingle ]
                "acosh",
                [
                    u64 "acosh" CorrectlyRounded.acosh
                    u32 "acoshSingle" CorrectlyRounded.acoshSingle
                ]
                "asinh",
                [
                    u64 "asinh" CorrectlyRounded.asinh
                    u32 "asinhSingle" CorrectlyRounded.asinhSingle
                ]
                "atanh",
                [
                    u64 "atanh" CorrectlyRounded.atanh
                    u32 "atanhSingle" CorrectlyRounded.atanhSingle
                ]
                "cosh",
                [
                    u64 "cosh" CorrectlyRounded.cosh
                    u32 "coshSingle" CorrectlyRounded.coshSingle
                ]
                "sinh",
                [
                    u64 "sinh" CorrectlyRounded.sinh
                    u32 "sinhSingle" CorrectlyRounded.sinhSingle
                ]
                "tanh",
                [
                    u64 "tanh" CorrectlyRounded.tanh
                    u32 "tanhSingle" CorrectlyRounded.tanhSingle
                ]
                "exp", [ u64 "exp" CorrectlyRounded.exp ; u32 "expSingle" CorrectlyRounded.expSingle ]
                "log", [ u64 "log" CorrectlyRounded.log ; u32 "logSingle" CorrectlyRounded.logSingle ]
                "log10",
                [
                    u64 "log10" CorrectlyRounded.log10
                    u32 "log10Single" CorrectlyRounded.log10Single
                ]
                "log2",
                [
                    u64 "log2" CorrectlyRounded.log2
                    u32 "log2Single" CorrectlyRounded.log2Single
                ]
                "cbrt",
                [
                    u64 "cbrt" CorrectlyRounded.cbrt
                    u32 "cbrtSingle" CorrectlyRounded.cbrtSingle
                ]
                "pow",
                [
                    binary64 "pow" CorrectlyRounded.pow
                    binary32 "powSingle" CorrectlyRounded.powSingle
                ]
                "sqrt",
                [
                    u64 "sqrt" CorrectlyRounded.sqrt
                    u32 "sqrtSingle" CorrectlyRounded.sqrtSingle
                ]
                "ceil",
                [
                    u64 "ceiling" CorrectlyRounded.ceiling
                    u32 "ceilingSingle" CorrectlyRounded.ceilingSingle
                ]
                "floor",
                [
                    u64 "floor" CorrectlyRounded.floor
                    u32 "floorSingle" CorrectlyRounded.floorSingle
                ]
                "trunc",
                [
                    u64 "truncate" CorrectlyRounded.truncate
                    u32 "truncateSingle" CorrectlyRounded.truncateSingle
                ]
                // `Math.Round(double)` rounds half to even, which is C's `nearbyint` in the default rounding direction,
                // not C's `round`, which rounds half away from zero.
                "nearbyint", [ u64 "round" CorrectlyRounded.round ]
                "fma",
                [
                    {
                        Label = "fusedMultiplyAdd"
                        Method = "fusedMultiplyAdd"
                        Width = Width.Binary64
                        Arity = 3
                        Call =
                            fun args ->
                                ofDouble (
                                    CorrectlyRounded.fusedMultiplyAdd
                                        (toDouble args.[0])
                                        (toDouble args.[1])
                                        (toDouble args.[2])
                                )
                    }
                    {
                        Label = "fusedMultiplyAddSingle"
                        Method = "fusedMultiplyAddSingle"
                        Width = Width.Binary32
                        Arity = 3
                        Call =
                            fun args ->
                                ofSingle (
                                    CorrectlyRounded.fusedMultiplyAddSingle
                                        (toSingle args.[0])
                                        (toSingle args.[1])
                                        (toSingle args.[2])
                                )
                    }
                ]
            ]

    /// The values of a format nearest to pi, pi/2, pi/4 and 3pi/4, which is what F.10's "returns ±π" and so on mean of
    /// a correctly rounded function.
    type private Angles =
        {
            Pi : float
            HalfPi : float
            QuarterPi : float
            ThreeQuarterPi : float
        }

    let private angles (width : Width) : Angles =
        // Computed independently of the library, from Machin's formula in exact rational arithmetic.
        match width with
        | Width.Binary64 ->
            {
                Pi = BitConverter.UInt64BitsToDouble 0x400921FB54442D18UL
                HalfPi = BitConverter.UInt64BitsToDouble 0x3FF921FB54442D18UL
                QuarterPi = BitConverter.UInt64BitsToDouble 0x3FE921FB54442D18UL
                ThreeQuarterPi = BitConverter.UInt64BitsToDouble 0x4002D97C7F3321D2UL
            }
        | Width.Binary32 ->
            {
                Pi = float (TestCorrectlyRounded.singleOfBitsUnfolded 0x40490FDBu)
                HalfPi = float (TestCorrectlyRounded.singleOfBitsUnfolded 0x3FC90FDBu)
                QuarterPi = float (TestCorrectlyRounded.singleOfBitsUnfolded 0x3F490FDBu)
                ThreeQuarterPi = float (TestCorrectlyRounded.singleOfBitsUnfolded 0x4016CBE4u)
            }

    let private isPositiveZero (x : float) : bool = BitConverter.DoubleToUInt64Bits x = 0UL

    let private isNegativeZero (x : float) : bool =
        BitConverter.DoubleToUInt64Bits x = 0x8000_0000_0000_0000UL

    let private isZero (x : float) : bool = x = 0.0
    let private isInfinite (x : float) : bool = Double.IsInfinity x
    let private isFinite (x : float) : bool = Double.IsFinite x
    let private isInteger (y : float) : bool = isFinite y && Math.Floor y = y

    /// Every double at or above 2^53 in magnitude is even.
    let private isOddInteger (y : float) : bool =
        isInteger y && abs y < 9007199254740992.0 && Math.IEEERemainder (y, 2.0) <> 0.0

    let private withSignOf (sign : float) (magnitude : float) : float = Math.CopySign (magnitude, sign)

    [<RequireQualifiedAccess>]
    type private Expected =
        /// Exactly this value, the sign of a zero included.
        | Value of float
        /// Some quiet NaN, which is what F.10 means by a NaN (F.2.1); it does not say which.
        | NaN

    /// One special case of F.10: the arguments it covers (as doubles: exact for float32 arguments too), and the
    /// answer it requires of them at a width.
    type private Clause =
        {
            /// The subclause, and a letter for the clause's position in its list.
            Id : string
            Function : string
            Text : string
            Covers : float[] -> bool
            Requires : Width -> float[] -> Expected
        }

    let private clause
        (id : string)
        (fn : string)
        (text : string)
        (covers : float[] -> bool)
        (requires : Width -> float[] -> Expected)
        : Clause
        =
        {
            Id = id
            Function = fn
            Text = text
            Covers = covers
            Requires = requires
        }

    let private exactly (x : float) : Width -> float[] -> Expected = fun _ _ -> Expected.Value x
    let private aNaN : Width -> float[] -> Expected = fun _ _ -> Expected.NaN

    let private itsArgument : Width -> float[] -> Expected =
        fun _ args -> Expected.Value args.[0]

    let private angleWithSignOfFirst (pick : Angles -> float) : Width -> float[] -> Expected =
        fun width args -> Expected.Value (withSignOf args.[0] (pick (angles width)))

    /// Every special case F.10 states for a function in `implementations`. A NaN in a clause means a quiet NaN: C17
    /// does not define signalling NaNs (F.2.1).
    let private clauses : Clause list =
        [
            clause "F.10.1.1a" "acos" "acos(1) returns +0" (fun a -> a.[0] = 1.0) (exactly 0.0)
            clause "F.10.1.1b" "acos" "acos(x) returns a NaN for |x| > 1" (fun a -> abs a.[0] > 1.0) aNaN
            clause "F.10.1.2a" "asin" "asin(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.1.2b" "asin" "asin(x) returns a NaN for |x| > 1" (fun a -> abs a.[0] > 1.0) aNaN
            clause "F.10.1.3a" "atan" "atan(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause
                "F.10.1.3b"
                "atan"
                "atan(±∞) returns ±π/2"
                (fun a -> isInfinite a.[0])
                (angleWithSignOfFirst _.HalfPi)

            clause
                "F.10.1.4a"
                "atan2"
                "atan2(±0, −0) returns ±π"
                (fun a -> isZero a.[0] && isNegativeZero a.[1])
                (angleWithSignOfFirst _.Pi)
            clause
                "F.10.1.4b"
                "atan2"
                "atan2(±0, +0) returns ±0"
                (fun a -> isZero a.[0] && isPositiveZero a.[1])
                itsArgument
            clause
                "F.10.1.4c"
                "atan2"
                "atan2(±0, x) returns ±π for x < 0"
                (fun a -> isZero a.[0] && a.[1] < 0.0)
                (angleWithSignOfFirst _.Pi)
            clause
                "F.10.1.4d"
                "atan2"
                "atan2(±0, x) returns ±0 for x > 0"
                (fun a -> isZero a.[0] && a.[1] > 0.0)
                itsArgument
            clause
                "F.10.1.4e"
                "atan2"
                "atan2(y, ±0) returns −π/2 for y < 0"
                (fun a -> a.[0] < 0.0 && isZero a.[1])
                (fun width _ -> Expected.Value -(angles width).HalfPi)
            clause
                "F.10.1.4f"
                "atan2"
                "atan2(y, ±0) returns π/2 for y > 0"
                (fun a -> a.[0] > 0.0 && isZero a.[1])
                (fun width _ -> Expected.Value (angles width).HalfPi)
            clause
                "F.10.1.4g"
                "atan2"
                "atan2(±y, −∞) returns ±π for finite y > 0"
                (fun a -> isFinite a.[0] && not (isZero a.[0]) && Double.IsNegativeInfinity a.[1])
                (angleWithSignOfFirst _.Pi)
            clause
                "F.10.1.4h"
                "atan2"
                "atan2(±y, +∞) returns ±0 for finite y > 0"
                (fun a -> isFinite a.[0] && not (isZero a.[0]) && Double.IsPositiveInfinity a.[1])
                (fun _ a -> Expected.Value (withSignOf a.[0] 0.0))
            clause
                "F.10.1.4i"
                "atan2"
                "atan2(±∞, x) returns ±π/2 for finite x"
                (fun a -> isInfinite a.[0] && isFinite a.[1])
                (angleWithSignOfFirst _.HalfPi)
            clause
                "F.10.1.4j"
                "atan2"
                "atan2(±∞, −∞) returns ±3π/4"
                (fun a -> isInfinite a.[0] && Double.IsNegativeInfinity a.[1])
                (angleWithSignOfFirst _.ThreeQuarterPi)
            clause
                "F.10.1.4k"
                "atan2"
                "atan2(±∞, +∞) returns ±π/4"
                (fun a -> isInfinite a.[0] && Double.IsPositiveInfinity a.[1])
                (angleWithSignOfFirst _.QuarterPi)

            clause "F.10.1.5a" "cos" "cos(±0) returns 1" (fun a -> isZero a.[0]) (exactly 1.0)
            clause "F.10.1.5b" "cos" "cos(±∞) returns a NaN" (fun a -> isInfinite a.[0]) aNaN
            clause "F.10.1.6a" "sin" "sin(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.1.6b" "sin" "sin(±∞) returns a NaN" (fun a -> isInfinite a.[0]) aNaN
            clause "F.10.1.7a" "tan" "tan(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.1.7b" "tan" "tan(±∞) returns a NaN" (fun a -> isInfinite a.[0]) aNaN

            clause "F.10.2.1a" "acosh" "acosh(1) returns +0" (fun a -> a.[0] = 1.0) (exactly 0.0)
            clause "F.10.2.1b" "acosh" "acosh(x) returns a NaN for x < 1" (fun a -> a.[0] < 1.0) aNaN
            clause
                "F.10.2.1c"
                "acosh"
                "acosh(+∞) returns +∞"
                (fun a -> Double.IsPositiveInfinity a.[0])
                (exactly infinity)
            clause "F.10.2.2a" "asinh" "asinh(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.2.2b" "asinh" "asinh(±∞) returns ±∞" (fun a -> isInfinite a.[0]) itsArgument
            clause "F.10.2.3a" "atanh" "atanh(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause
                "F.10.2.3b"
                "atanh"
                "atanh(±1) returns ±∞"
                (fun a -> abs a.[0] = 1.0)
                (fun _ a -> Expected.Value (withSignOf a.[0] infinity))
            clause "F.10.2.3c" "atanh" "atanh(x) returns a NaN for |x| > 1" (fun a -> abs a.[0] > 1.0) aNaN
            clause "F.10.2.4a" "cosh" "cosh(±0) returns 1" (fun a -> isZero a.[0]) (exactly 1.0)
            clause "F.10.2.4b" "cosh" "cosh(±∞) returns +∞" (fun a -> isInfinite a.[0]) (exactly infinity)
            clause "F.10.2.5a" "sinh" "sinh(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.2.5b" "sinh" "sinh(±∞) returns ±∞" (fun a -> isInfinite a.[0]) itsArgument
            clause "F.10.2.6a" "tanh" "tanh(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause
                "F.10.2.6b"
                "tanh"
                "tanh(±∞) returns ±1"
                (fun a -> isInfinite a.[0])
                (fun _ a -> Expected.Value (withSignOf a.[0] 1.0))

            clause "F.10.3.1a" "exp" "exp(±0) returns 1" (fun a -> isZero a.[0]) (exactly 1.0)
            clause "F.10.3.1b" "exp" "exp(−∞) returns +0" (fun a -> Double.IsNegativeInfinity a.[0]) (exactly 0.0)
            clause "F.10.3.1c" "exp" "exp(+∞) returns +∞" (fun a -> Double.IsPositiveInfinity a.[0]) (exactly infinity)
            for fn, subclause in [ "log", "F.10.3.7" ; "log10", "F.10.3.8" ; "log2", "F.10.3.10" ] do
                clause $"%s{subclause}a" fn $"%s{fn}(±0) returns −∞" (fun a -> isZero a.[0]) (exactly -infinity)
                clause $"%s{subclause}b" fn $"%s{fn}(1) returns +0" (fun a -> a.[0] = 1.0) (exactly 0.0)
                clause $"%s{subclause}c" fn $"%s{fn}(x) returns a NaN for x < 0" (fun a -> a.[0] < 0.0) aNaN

                clause
                    $"%s{subclause}d"
                    fn
                    $"%s{fn}(+∞) returns +∞"
                    (fun a -> Double.IsPositiveInfinity a.[0])
                    (exactly infinity)

            clause "F.10.4.1a" "cbrt" "cbrt(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.4.1b" "cbrt" "cbrt(±∞) returns ±∞" (fun a -> isInfinite a.[0]) itsArgument

            clause
                "F.10.4.4a"
                "pow"
                "pow(±0, y) returns ±∞ for y an odd integer < 0"
                (fun a -> isZero a.[0] && isOddInteger a.[1] && a.[1] < 0.0)
                (fun _ a -> Expected.Value (withSignOf a.[0] infinity))
            clause
                "F.10.4.4b"
                "pow"
                "pow(±0, y) returns +∞ for y < 0, finite, and not an odd integer"
                (fun a -> isZero a.[0] && a.[1] < 0.0 && isFinite a.[1] && not (isOddInteger a.[1]))
                (exactly infinity)
            clause
                "F.10.4.4c"
                "pow"
                "pow(±0, −∞) returns +∞"
                (fun a -> isZero a.[0] && Double.IsNegativeInfinity a.[1])
                (exactly infinity)
            clause
                "F.10.4.4d"
                "pow"
                "pow(±0, y) returns ±0 for y an odd integer > 0"
                (fun a -> isZero a.[0] && isOddInteger a.[1] && a.[1] > 0.0)
                itsArgument
            clause
                "F.10.4.4e"
                "pow"
                "pow(±0, y) returns +0 for y > 0 and not an odd integer"
                (fun a -> isZero a.[0] && a.[1] > 0.0 && not (isOddInteger a.[1]))
                (exactly 0.0)
            clause "F.10.4.4f" "pow" "pow(−1, ±∞) returns 1" (fun a -> a.[0] = -1.0 && isInfinite a.[1]) (exactly 1.0)
            clause "F.10.4.4g" "pow" "pow(+1, y) returns 1 for any y, even a NaN" (fun a -> a.[0] = 1.0) (exactly 1.0)
            clause "F.10.4.4h" "pow" "pow(x, ±0) returns 1 for any x, even a NaN" (fun a -> isZero a.[1]) (exactly 1.0)
            clause
                "F.10.4.4i"
                "pow"
                "pow(x, y) returns a NaN for finite x < 0 and finite non-integer y"
                (fun a -> isFinite a.[0] && a.[0] < 0.0 && isFinite a.[1] && not (isInteger a.[1]))
                aNaN
            clause
                "F.10.4.4j"
                "pow"
                "pow(x, −∞) returns +∞ for |x| < 1"
                (fun a -> abs a.[0] < 1.0 && Double.IsNegativeInfinity a.[1])
                (exactly infinity)
            clause
                "F.10.4.4k"
                "pow"
                "pow(x, −∞) returns +0 for |x| > 1"
                (fun a -> abs a.[0] > 1.0 && Double.IsNegativeInfinity a.[1])
                (exactly 0.0)
            clause
                "F.10.4.4l"
                "pow"
                "pow(x, +∞) returns +0 for |x| < 1"
                (fun a -> abs a.[0] < 1.0 && Double.IsPositiveInfinity a.[1])
                (exactly 0.0)
            clause
                "F.10.4.4m"
                "pow"
                "pow(x, +∞) returns +∞ for |x| > 1"
                (fun a -> abs a.[0] > 1.0 && Double.IsPositiveInfinity a.[1])
                (exactly infinity)
            clause
                "F.10.4.4n"
                "pow"
                "pow(−∞, y) returns −0 for y an odd integer < 0"
                (fun a -> Double.IsNegativeInfinity a.[0] && isOddInteger a.[1] && a.[1] < 0.0)
                (exactly -0.0)
            clause
                "F.10.4.4o"
                "pow"
                "pow(−∞, y) returns +0 for y < 0 and not an odd integer"
                (fun a -> Double.IsNegativeInfinity a.[0] && a.[1] < 0.0 && not (isOddInteger a.[1]))
                (exactly 0.0)
            clause
                "F.10.4.4p"
                "pow"
                "pow(−∞, y) returns −∞ for y an odd integer > 0"
                (fun a -> Double.IsNegativeInfinity a.[0] && isOddInteger a.[1] && a.[1] > 0.0)
                (exactly -infinity)
            clause
                "F.10.4.4q"
                "pow"
                "pow(−∞, y) returns +∞ for y > 0 and not an odd integer"
                (fun a -> Double.IsNegativeInfinity a.[0] && a.[1] > 0.0 && not (isOddInteger a.[1]))
                (exactly infinity)
            clause
                "F.10.4.4r"
                "pow"
                "pow(+∞, y) returns +0 for y < 0"
                (fun a -> Double.IsPositiveInfinity a.[0] && a.[1] < 0.0)
                (exactly 0.0)
            clause
                "F.10.4.4s"
                "pow"
                "pow(+∞, y) returns +∞ for y > 0"
                (fun a -> Double.IsPositiveInfinity a.[0] && a.[1] > 0.0)
                (exactly infinity)

            // F.10.4.5 defers to IEC 60559's squareRoot, whose special values are these (IEC 60559 clauses 6.3 and 7.2).
            clause "F.10.4.5a" "sqrt" "sqrt(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
            clause "F.10.4.5b" "sqrt" "sqrt(x) returns a NaN for x < 0" (fun a -> a.[0] < 0.0) aNaN
            clause
                "F.10.4.5c"
                "sqrt"
                "sqrt(+∞) returns +∞"
                (fun a -> Double.IsPositiveInfinity a.[0])
                (exactly infinity)

            for fn, subclause in
                [
                    "ceil", "F.10.6.1"
                    "floor", "F.10.6.2"
                    "nearbyint", "F.10.6.3"
                    "trunc", "F.10.6.8"
                ] do
                clause $"%s{subclause}a" fn $"%s{fn}(±0) returns ±0" (fun a -> isZero a.[0]) itsArgument
                clause $"%s{subclause}b" fn $"%s{fn}(±∞) returns ±∞" (fun a -> isInfinite a.[0]) itsArgument

            // F.10.10.1's first clause, that fma is correctly rounded, is a property of every argument rather than a
            // special case; `TestCorrectlyRounded` holds it against an exact oracle.
            let infiniteTimesZero (a : float[]) : bool =
                (isInfinite a.[0] && isZero a.[1]) || (isZero a.[0] && isInfinite a.[1])

            clause
                "F.10.10.1b"
                "fma"
                "fma(x, y, z) returns a NaN if one of x and y is infinite, the other is zero, and z is a NaN"
                (fun a -> infiniteTimesZero a && Double.IsNaN a.[2])
                aNaN

            clause
                "F.10.10.1c"
                "fma"
                "fma(x, y, z) returns a NaN if one of x and y is infinite, the other is zero, and z is not a NaN"
                (fun a -> infiniteTimesZero a && not (Double.IsNaN a.[2]))
                aNaN

            clause
                "F.10.10.1d"
                "fma"
                "fma(x, y, z) returns a NaN if x times y is an exact infinity and z is an infinity of the opposite sign"
                (fun a ->
                    let productIsInfinite =
                        (isInfinite a.[0] && not (isZero a.[1]) && not (Double.IsNaN a.[1]))
                        || (isInfinite a.[1] && not (isZero a.[0]) && not (Double.IsNaN a.[0]))

                    productIsInfinite
                    && isInfinite a.[2]
                    && (Double.IsNegative a.[0] <> Double.IsNegative a.[1]) <> Double.IsNegative a.[2]
                )
                aNaN
        ]

    /// Quiet NaNs of either sign, with and without a payload.
    let private quietNaNs (width : Width) : Value list =
        match width with
        | Width.Binary64 ->
            [
                0x7FF8_0000_0000_0000UL
                0xFFF8_0000_0000_0000UL
                0x7FF8_0000_0000_ABCDUL
                0xFFFC_0000_1234_5678UL
            ]
            |> List.map (BitConverter.UInt64BitsToDouble >> ofDouble)
        | Width.Binary32 ->
            [ 0x7FC0_0000u ; 0xFFC0_0000u ; 0x7FC0_ABCDu ; 0xFFE0_1234u ]
            |> List.map (TestCorrectlyRounded.singleOfBitsUnfolded >> ofSingle)

    // The arguments are swept rather than generated: most clauses cover a set of measure zero (a zero, an infinity, 1,
    // an odd integer), which a generator would almost never hit.

    /// The values each argument is swept over: the zeros and infinities; the extremes of the subnormals and the
    /// smallest normal; values either side of 1; odd and even integers up to and past the last odd one; the largest
    /// finite value; and random finite values, both over every exponent and small.
    let private sweep (width : Width) : Value list =
        match width with
        | Width.Binary64 ->
            let named =
                [
                    BitConverter.UInt64BitsToDouble 1UL
                    BitConverter.UInt64BitsToDouble 0x000F_FFFF_FFFF_FFFFUL
                    BitConverter.UInt64BitsToDouble 0x0010_0000_0000_0000UL
                    1e-300
                    0.1
                    0.5
                    0.75
                    BitConverter.UInt64BitsToDouble 0x3FEF_FFFF_FFFF_FFFFUL
                    1.0
                    BitConverter.UInt64BitsToDouble 0x3FF0_0000_0000_0001UL
                    1.5
                    2.0
                    2.5
                    3.0
                    4.0
                    5.0
                    10.0
                    Math.PI
                    4503599627370497.0 // 2^52 + 1
                    9007199254740991.0 // 2^53 - 1, the largest odd double
                    9007199254740992.0
                    9007199254740994.0
                    1e20
                    9223372036854775808.0
                    1e300
                    Double.MaxValue
                ]

            let random = Random 20261220

            let anyFinite =
                List.init
                    60
                    (fun _ ->
                        let rec draw () : float =
                            let x =
                                BitConverter.UInt64BitsToDouble (
                                    uint64 (random.NextInt64 ())
                                    ||| (if random.Next 2 = 0 then 0UL else 0x8000_0000_0000_0000UL)
                                )

                            if Double.IsFinite x then x else draw ()

                        draw ()
                    )

            let small = List.init 30 (fun _ -> (random.NextDouble () - 0.5) * 8.0)

            [ 0.0 ; -0.0 ; infinity ; -infinity ]
            @ (named |> List.collect (fun x -> [ x ; -x ]))
            @ anyFinite
            @ small
            |> List.map ofDouble
        | Width.Binary32 ->
            let named =
                [
                    TestCorrectlyRounded.singleOfBitsUnfolded 1u
                    TestCorrectlyRounded.singleOfBitsUnfolded 0x007F_FFFFu
                    TestCorrectlyRounded.singleOfBitsUnfolded 0x0080_0000u
                    1e-30f
                    0.1f
                    0.5f
                    0.75f
                    TestCorrectlyRounded.singleOfBitsUnfolded 0x3F7F_FFFFu
                    1.0f
                    TestCorrectlyRounded.singleOfBitsUnfolded 0x3F80_0001u
                    1.5f
                    2.0f
                    2.5f
                    3.0f
                    4.0f
                    5.0f
                    10.0f
                    MathF.PI
                    8388609.0f // 2^23 + 1
                    16777215.0f // 2^24 - 1, the largest odd float32
                    16777216.0f
                    16777218.0f
                    1e20f
                    9223372036854775808.0f
                    1e30f
                    Single.MaxValue
                ]

            let random = Random 20261221

            let anyFinite =
                List.init
                    60
                    (fun _ ->
                        let rec draw () : float32 =
                            let x =
                                TestCorrectlyRounded.singleOfBitsUnfolded (
                                    uint32 (random.Next ()) ||| (if random.Next 2 = 0 then 0u else 0x8000_0000u)
                                )

                            if Single.IsFinite x then x else draw ()

                        draw ()
                    )

            let small = List.init 30 (fun _ -> float32 ((random.NextDouble () - 0.5) * 8.0))

            [ 0.0f ; -0.0f ; infinityf ; -infinityf ]
            @ (named |> List.collect (fun x -> [ x ; -x ]))
            @ anyFinite
            @ small
            |> List.map ofSingle

    /// A shorter sweep for three arguments: the zeros, the infinities, the smallest subnormal and a few small values.
    let private shortSweep (width : Width) : Value list =
        let one (x : float) : Value =
            match width with
            | Width.Binary64 -> ofDouble x
            | Width.Binary32 -> ofSingle (float32 x)

        let smallestSubnormal =
            match width with
            | Width.Binary64 -> ofDouble (BitConverter.UInt64BitsToDouble 1UL)
            | Width.Binary32 -> ofSingle (TestCorrectlyRounded.singleOfBitsUnfolded 1u)

        [
            0.0
            -0.0
            infinity
            -infinity
            0.5
            -0.5
            1.0
            -1.0
            1.5
            -1.5
            2.0
            -2.0
            3.0
            -3.0
        ]
        |> List.map one
        |> List.append [ smallestSubnormal ]

    let rec private tuples (n : int) (pool : Value list) : Value list list =
        if n = 0 then
            [ [] ]
        else
            [
                for v in pool do
                    for rest in tuples (n - 1) pool do
                        yield v :: rest
            ]

    let private argumentsFor (implementation : Implementation) : Value[] list =
        let pool =
            match implementation.Arity with
            | 3 ->
                shortSweep implementation.Width
                @ List.truncate 2 (quietNaNs implementation.Width)
            | _ -> sweep implementation.Width @ quietNaNs implementation.Width

        tuples implementation.Arity pool |> List.map Array.ofList

    let private implementation (label : string) : Implementation =
        implementations
        |> Map.values
        |> Seq.concat
        |> Seq.filter (fun i -> i.Label = label)
        |> Seq.exactlyOne

    let private describe (implementation : Implementation) (args : Value[]) (result : Value) : string =
        let shown = args |> Array.map (show implementation.Width) |> String.concat ", "
        $"%s{implementation.Label}(%s{shown}) = %s{show implementation.Width result}"

    let clauseCases : TestCaseData list =
        [
            for c in clauses do
                for i in Map.find c.Function implementations do
                    yield TestCaseData(c.Id, i.Label).SetName $"%s{c.Id} %s{i.Label}"
        ]

    [<TestCaseSource(nameof clauseCases)>]
    let ``each F.10 special case holds, at each width`` (clauseId : string) (label : string) : unit =
        let c = clauses |> List.filter (fun c -> c.Id = clauseId) |> List.exactlyOne
        let impl = implementation label

        let covered =
            argumentsFor impl
            |> List.filter (fun args -> c.Covers (args |> Array.map _.AsDouble))

        // A clause that the sweep never reaches is not being tested.
        if covered.IsEmpty then
            failwith $"%s{c.Id} (%s{c.Text}): no argument in the sweep is covered, for %s{label}"

        covered
        |> List.choose (fun args ->
            let result = impl.Call args

            let holds =
                match c.Requires impl.Width (args |> Array.map _.AsDouble) with
                | Expected.NaN -> result.IsQuietNaN
                | Expected.Value expected ->
                    not result.IsNaN
                    && BitConverter.DoubleToUInt64Bits result.AsDouble = BitConverter.DoubleToUInt64Bits expected

            if holds then
                None
            else
                Some $"%s{c.Id} (%s{c.Text}): %s{describe impl args result}"
        )
        |> function
            | [] -> ()
            | failures -> failwith (String.concat "\n" failures)

    let implementationCases : TestCaseData list =
        [
            for i in implementations |> Map.values |> Seq.concat do
                yield TestCaseData(i.Label).SetName $"F.10 NaN arguments %s{i.Label}"
        ]

    [<TestCaseSource(nameof implementationCases)>]
    let ``a quiet NaN argument gives a NaN result, one of the NaN arguments itself, except where F.10 says otherwise``
        (label : string)
        : unit
        =
        // F.10 paragraph 11: a NaN argument gives a NaN result, except where a subclause says otherwise, which here is
        // only `pow(+1, y)` and `pow(x, ±0)`. Paragraph 13 recommends that the NaN be one of the NaN arguments, except
        // perhaps for its sign; this library keeps the sign too.
        let impl = implementation label

        let pool = shortSweep impl.Width @ quietNaNs impl.Width

        let cases =
            tuples impl.Arity pool
            |> List.map Array.ofList
            |> List.filter (Array.exists _.IsNaN)

        let statedOtherwise (args : Value[]) : bool =
            impl.Method.StartsWith "pow"
            && (args.[0].AsDouble = 1.0 || isZero args.[1].AsDouble)

        let failures =
            cases
            |> List.choose (fun args ->
                if statedOtherwise args then
                    None
                else
                    let result = impl.Call args

                    if result.IsNaN && args |> Array.exists (fun a -> a.IsNaN && a.Bits = result.Bits) then
                        None
                    else
                        Some (describe impl args result)
            )

        if cases.IsEmpty then
            failwith $"%s{label}: no case has a NaN argument"

        match failures with
        | [] -> ()
        | failures -> failwith (String.concat "\n" failures)

    [<Test>]
    let ``every public function implements a C function whose F.10 special cases are held here`` () : unit =
        let libraryModule : Type =
            match <@ CorrectlyRounded.sin 0.0 @> with
            | Patterns.Call (_, method, _) -> method.DeclaringType
            | other -> failwith $"expected the quotation to be a call, got %A{other}"

        let publicFunctions =
            libraryModule.GetMethods (BindingFlags.Public ||| BindingFlags.Static)
            |> Array.map _.Name
            |> Set.ofArray

        let held =
            implementations |> Map.values |> Seq.concat |> Seq.map _.Method |> Set.ofSeq

        Assert.That (Set.toList (Set.difference publicFunctions held), Is.Empty, "public functions with no F.10 entry")
        Assert.That (Set.toList (Set.difference held publicFunctions), Is.Empty, "entries naming no public function")

        // Every C function with an implementation has at least one clause.
        let unspecified =
            implementations
            |> Map.keys
            |> Seq.filter (fun fn -> not (clauses |> List.exists (fun c -> c.Function = fn)))
            |> List.ofSeq

        Assert.That (unspecified, Is.Empty, "C functions with no clause")
