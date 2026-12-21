namespace WoofWare.CorrectlyRoundedMath.Benchmarks

open System
open BenchmarkDotNet.Attributes
open WoofWare.CorrectlyRoundedMath

/// The arguments every benchmark iterates over: fixed, so that every run times the same calls.
[<RequireQualifiedAccess>]
module Arguments =

    /// Arguments per benchmark invocation; each benchmark reports the time of one call.
    [<Literal>]
    let Count = 64

    // A fixed linear congruential sequence.
    let private uniform : float array =
        let mutable state = 0x2545F4914F6CDD1DUL

        Array.init
            Count
            (fun _ ->
                state <- state * 6364136223846793005UL + 1442695040888963407UL
                float (state >>> 11) / float (1UL <<< 53)
            )

    /// Arguments in [-10, 10), the ordinary range of a trigonometric function's argument.
    let trigDoubles : float array = uniform |> Array.map (fun u -> 20.0 * u - 10.0)

    /// Arguments in [2^-10, 2^10), spread evenly over their binary exponent.
    let positiveDoubles : float array =
        uniform |> Array.map (fun u -> Math.Pow (2.0, 20.0 * u - 10.0))

    /// Exponents in [-8, 8), to go with `positiveDoubles` as `pow`'s arguments.
    let exponentDoubles : float array =
        uniform |> Array.rev |> Array.map (fun u -> 16.0 * u - 8.0)

    /// `trigDoubles` narrowed to float32.
    let trigSingles : float32 array = trigDoubles |> Array.map float32

    /// `positiveDoubles` narrowed to float32.
    let positiveSingles : float32 array = positiveDoubles |> Array.map float32

    /// `exponentDoubles` narrowed to float32.
    let exponentSingles : float32 array = exponentDoubles |> Array.map float32

/// Time per call of a few `CorrectlyRounded` functions, each beside the host's `Math` or `MathF` function it stands
/// in for, over the same arguments.
[<MemoryDiagnoser>]
[<InProcess>]
type MathBenchmarks () =

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.SinCorrectlyRounded () : float =
        let mutable acc = 0.0

        for x in Arguments.trigDoubles do
            acc <- acc + CorrectlyRounded.sin x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.SinHost () : float =
        let mutable acc = 0.0

        for x in Arguments.trigDoubles do
            acc <- acc + Math.Sin x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.SinSingleCorrectlyRounded () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.trigSingles do
            acc <- acc + CorrectlyRounded.sinSingle x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.SinSingleHost () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.trigSingles do
            acc <- acc + MathF.Sin x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.ExpCorrectlyRounded () : float =
        let mutable acc = 0.0

        for x in Arguments.trigDoubles do
            acc <- acc + CorrectlyRounded.exp x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.ExpHost () : float =
        let mutable acc = 0.0

        for x in Arguments.trigDoubles do
            acc <- acc + Math.Exp x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.ExpSingleCorrectlyRounded () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.trigSingles do
            acc <- acc + CorrectlyRounded.expSingle x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.ExpSingleHost () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.trigSingles do
            acc <- acc + MathF.Exp x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.LogCorrectlyRounded () : float =
        let mutable acc = 0.0

        for x in Arguments.positiveDoubles do
            acc <- acc + CorrectlyRounded.log x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.LogHost () : float =
        let mutable acc = 0.0

        for x in Arguments.positiveDoubles do
            acc <- acc + Math.Log x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.LogSingleCorrectlyRounded () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.positiveSingles do
            acc <- acc + CorrectlyRounded.logSingle x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.LogSingleHost () : float32 =
        let mutable acc = 0.0f

        for x in Arguments.positiveSingles do
            acc <- acc + MathF.Log x

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.PowCorrectlyRounded () : float =
        let mutable acc = 0.0

        for i in 0 .. Arguments.Count - 1 do
            acc <-
                acc
                + CorrectlyRounded.pow Arguments.positiveDoubles.[i] Arguments.exponentDoubles.[i]

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.PowHost () : float =
        let mutable acc = 0.0

        for i in 0 .. Arguments.Count - 1 do
            acc <- acc + Math.Pow (Arguments.positiveDoubles.[i], Arguments.exponentDoubles.[i])

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.PowSingleCorrectlyRounded () : float32 =
        let mutable acc = 0.0f

        for i in 0 .. Arguments.Count - 1 do
            acc <-
                acc
                + CorrectlyRounded.powSingle Arguments.positiveSingles.[i] Arguments.exponentSingles.[i]

        acc

    [<Benchmark(OperationsPerInvoke = Arguments.Count)>]
    member _.PowSingleHost () : float32 =
        let mutable acc = 0.0f

        for i in 0 .. Arguments.Count - 1 do
            acc <- acc + MathF.Pow (Arguments.positiveSingles.[i], Arguments.exponentSingles.[i])

        acc
