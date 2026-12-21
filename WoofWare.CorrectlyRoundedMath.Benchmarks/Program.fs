namespace WoofWare.CorrectlyRoundedMath.Benchmarks

open BenchmarkDotNet.Running

module Program =

    [<EntryPoint>]
    let main (args : string array) : int =
        BenchmarkSwitcher.FromAssembly(typeof<MathBenchmarks>.Assembly).Run args
        |> ignore

        0
