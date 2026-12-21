namespace WoofWare.CorrectlyRoundedMath.Test

open System.Reflection
open Microsoft.FSharp.Quotations
open NUnit.Framework
open ApiSurface
open WoofWare.CorrectlyRoundedMath

[<TestFixture>]
module TestSurface =
    // The library exposes a module and no type, so its assembly is found from a call into it.
    let assembly : Assembly =
        match <@ CorrectlyRounded.sin 0.0 @> with
        | Patterns.Call (_, method, _) -> method.DeclaringType.Assembly
        | other -> failwith $"TestSurface: expected the quotation to be a call, got %A{other}"

    [<Test>]
    let ``Ensure API surface has not been modified`` () = ApiSurface.assertIdentical assembly

    [<Test ; Explicit>]
    let ``Update API surface`` () =
        ApiSurface.writeAssemblyBaseline assembly

    [<Test>]
    let ``Ensure public API is fully documented`` () =
        DocCoverage.assertFullyDocumented assembly

    [<Test>]
    // https://github.com/nunit/nunit3-vs-adapter/issues/876
    let ``EnsureVersionIsMonotonic`` () =
        MonotonicVersion.validate assembly "WoofWare.CorrectlyRoundedMath"
