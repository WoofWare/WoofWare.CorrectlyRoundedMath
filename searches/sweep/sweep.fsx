// Checks one of the library's one-argument binary32 functions on every finite float32 against MPFR's correctly rounded
// binary32 answer, and prints every disagreement and a count. Where MPFR's answer is a NaN (a domain error), any NaN
// passes: which NaN the library gives, like its answers at the infinities and at NaN arguments, which this skips, is
// for the special-case tables in the tests.
//
// Usage: dotnet fsi --optimize+ sweep.fsx <function> <workers> [<first chunk> <chunk count>]
//   <function> is the library's name for it, such as tanhSingle; run with no arguments for the list.
//   A chunk is 2^16 consecutive bit patterns, of 65536; the optional range sweeps only those chunks.
// It loads the Release build of the library (build it first) and the MPFR shared library named by the environment
// variable MPFR_LIBRARY.
#r "../../WoofWare.CorrectlyRoundedMath/bin/Release/net8.0/WoofWare.CorrectlyRoundedMath.dll"

open System
open System.Runtime.InteropServices
open System.Threading
open WoofWare.CorrectlyRoundedMath

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrInit2 = delegate of nativeint * int64 -> unit

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrSetFlt = delegate of nativeint * float32 * int -> int

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrUnary = delegate of nativeint * nativeint * int -> int

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrSubnormalize = delegate of nativeint * int * int -> int

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrGetFlt = delegate of nativeint * int -> float32

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrSetExp = delegate of int64 -> int

[<UnmanagedFunctionPointer(CallingConvention.Cdecl)>]
type MpfrPredicate = delegate of unit -> int

let functions: (string * (float32 -> float32) * string) list =
    [
        "sinSingle", CorrectlyRounded.sinSingle, "mpfr_sin"
        "cosSingle", CorrectlyRounded.cosSingle, "mpfr_cos"
        "tanSingle", CorrectlyRounded.tanSingle, "mpfr_tan"
        "sinhSingle", CorrectlyRounded.sinhSingle, "mpfr_sinh"
        "coshSingle", CorrectlyRounded.coshSingle, "mpfr_cosh"
        "tanhSingle", CorrectlyRounded.tanhSingle, "mpfr_tanh"
        "asinSingle", CorrectlyRounded.asinSingle, "mpfr_asin"
        "acosSingle", CorrectlyRounded.acosSingle, "mpfr_acos"
        "atanSingle", CorrectlyRounded.atanSingle, "mpfr_atan"
        "asinhSingle", CorrectlyRounded.asinhSingle, "mpfr_asinh"
        "acoshSingle", CorrectlyRounded.acoshSingle, "mpfr_acosh"
        "atanhSingle", CorrectlyRounded.atanhSingle, "mpfr_atanh"
        "expSingle", CorrectlyRounded.expSingle, "mpfr_exp"
        "logSingle", CorrectlyRounded.logSingle, "mpfr_log"
        "log2Single", CorrectlyRounded.log2Single, "mpfr_log2"
        "log10Single", CorrectlyRounded.log10Single, "mpfr_log10"
        "cbrtSingle", CorrectlyRounded.cbrtSingle, "mpfr_cbrt"
        "sqrtSingle", CorrectlyRounded.sqrtSingle, "mpfr_sqrt"
    ]

let args = fsi.CommandLineArgs |> Array.skip 1

let name, f, mpfrName =
    let wanted = if args.Length >= 2 then args.[0] else ""

    match functions |> List.tryFind (fun (n, _, _) -> n = wanted) with
    | Some found -> found
    | None ->
        eprintfn "Usage: dotnet fsi --optimize+ sweep.fsx <function> <workers> [<first chunk> <chunk count>]"
        eprintfn "Functions: %s" (functions |> List.map (fun (n, _, _) -> n) |> String.concat ", ")
        exit 2

let workers = int args.[1]

if workers < 1 then
    eprintfn "The worker count must be at least 1."
    exit 2

let firstChunk, chunkCount =
    match args.Length with
    | 2 -> 0, 65536
    | 4 -> int args.[2], int args.[3]
    | _ ->
        // A first chunk without its count must not quietly become the whole sweep.
        eprintfn "Usage: dotnet fsi --optimize+ sweep.fsx <function> <workers> [<first chunk> <chunk count>]"
        exit 2

// A chunk beyond the last would wrap round onto the first chunks' bit patterns, and report them as other ones.
if firstChunk < 0 || chunkCount < 1 || int64 firstChunk + int64 chunkCount > 65536L then
    eprintfn "The chunks [%d, %d) are not within [0, 65536)." firstChunk (int64 firstChunk + int64 chunkCount)
    exit 2

let mpfr =
    match Environment.GetEnvironmentVariable "MPFR_LIBRARY" with
    | null
    | "" ->
        eprintfn "Set MPFR_LIBRARY to the path of MPFR's shared library (libmpfr.dylib or libmpfr.so)."
        exit 2
    | path -> NativeLibrary.Load path

let bind<'d when 'd :> Delegate> (symbol: string) : 'd =
    Marshal.GetDelegateForFunctionPointer<'d>(NativeLibrary.GetExport(mpfr, symbol))

let init2 = bind<MpfrInit2> "mpfr_init2"
let setFlt = bind<MpfrSetFlt> "mpfr_set_flt"
let reference = bind<MpfrUnary> mpfrName
let subnormalize = bind<MpfrSubnormalize> "mpfr_subnormalize"
let getFlt = bind<MpfrGetFlt> "mpfr_get_flt"
let setEmin = bind<MpfrSetExp> "mpfr_set_emin"
let setEmax = bind<MpfrSetExp> "mpfr_set_emax"

// The exponent range is per thread only in an MPFR built thread-safe; in any other, one worker's call would change
// another's range mid-evaluation.
if workers > 1 && (bind<MpfrPredicate> "mpfr_buildopt_tls_p").Invoke() = 0 then
    eprintfn "This MPFR is not built thread-safe, so its exponent range is shared between workers: use one worker."
    exit 2

// MPFR_RNDN.
let nearest = 0

/// MPFR's correctly rounded binary32 answer at `x`: 24 bits, with binary32's exponent range, so that subnormal and
/// overflowing results round as they do in binary32. MPFR's exponent range is per thread, so set it on every call.
let correctlyRounded (operand: nativeint) (result: nativeint) (x: float32) : float32 =
    setEmin.Invoke -148L |> ignore
    setEmax.Invoke 128L |> ignore
    setFlt.Invoke(operand, x, nearest) |> ignore
    let inexact = reference.Invoke(result, operand, nearest)
    subnormalize.Invoke(result, inexact, nearest) |> ignore
    getFlt.Invoke(result, nearest)

let chunkSize = 1L <<< 16
let mutable checkedCount = 0L
let mutable mismatches = 0L
let mutable doneChunks = 0
let gate = obj ()
let stopwatch = Diagnostics.Stopwatch.StartNew()
let options = Tasks.ParallelOptions(MaxDegreeOfParallelism = workers)

Tasks.Parallel.For(
    firstChunk,
    firstChunk + chunkCount,
    options,
    fun (c: int) ->
        // An mpfr_t is 32 bytes on a 64-bit platform; these are never freed, one pair per chunk.
        let operand = Marshal.AllocHGlobal 64
        let result = Marshal.AllocHGlobal 64
        init2.Invoke(operand, 24L)
        init2.Invoke(result, 24L)
        let mutable localChecked = 0L
        let mutable localBad = 0L

        for i in 0L .. chunkSize - 1L do
            let bits = uint32 (int64 c * chunkSize + i)
            let x = BitConverter.UInt32BitsToSingle bits

            if Single.IsFinite x then
                localChecked <- localChecked + 1L
                let expected = correctlyRounded operand result x
                let actual = f x

                let agrees =
                    if Single.IsNaN expected then
                        Single.IsNaN actual
                    else
                        BitConverter.SingleToUInt32Bits actual = BitConverter.SingleToUInt32Bits expected

                if not agrees then
                    localBad <- localBad + 1L

                    lock gate (fun () ->
                        printfn
                            "MISMATCH %s x bits %08x: expected %08x, got %08x"
                            name
                            bits
                            (BitConverter.SingleToUInt32Bits expected)
                            (BitConverter.SingleToUInt32Bits actual))

        Interlocked.Add(&checkedCount, localChecked) |> ignore
        Interlocked.Add(&mismatches, localBad) |> ignore
        let finished = Interlocked.Increment &doneChunks

        if finished % 1024 = 0 then
            lock gate (fun () ->
                printfn
                    "%d/%d chunks, %d checked, %d mismatches, %O"
                    finished
                    chunkCount
                    (Volatile.Read &checkedCount)
                    (Volatile.Read &mismatches)
                    stopwatch.Elapsed)
)
|> ignore

printfn
    "%s: checked %d finite float32s in chunks [%d, %d): %d mismatches, in %O"
    name
    checkedCount
    firstChunk
    (firstChunk + chunkCount)
    mismatches
    stopwatch.Elapsed

exit (if mismatches = 0L then 0 else 1)
