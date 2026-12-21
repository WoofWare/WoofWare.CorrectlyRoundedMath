// Checks the library's powSingle against MPFR's answers in the output of `probe search` and `probe midpoints`. Each
// `near`, `witness`, `exactmid`, `mid` and `sample` line gives (x, y) and MPFR's correctly rounded x^y; the checker
// computes powSingle on each and prints every pair at which it differs, and a count of each kind.
//
// It fails, rather than certify agreement, when the file cannot be the whole output it claims to be, or when the
// probe's reference cannot be trusted:
// * no file to check;
// * a file with no line to check; or without the probe's closing `rows complete` record, or a `rows worker` totals line
//   from each of the workers that record names and from no other; or whose lines of some kind number other than those
//   totals say (a truncated or edited output);
// * a line that starts as one of the kinds above but does not parse;
// * an `ENUMERATION ERROR` (the probe's integer answer disagreed with MPFR's), a `FILTER MISMATCH` (its fast filter
//   disagreed with MPFR), or an `undecided` pair (300 bits did not settle the rounding);
// * two lines giving one pair different answers, or two `mid` lines in one file giving the same pair.
//
// Usage: dotnet fsi check.fsx <probe output>...
// It loads the Release build of the library; build it first.
#r "../../WoofWare.CorrectlyRoundedMath/bin/Release/net8.0/WoofWare.CorrectlyRoundedMath.dll"

open System
open System.Collections.Generic
open System.Text.RegularExpressions
open WoofWare.CorrectlyRoundedMath

let rowKinds = set [ "near"; "witness"; "exactmid"; "mid"; "sample" ]

let rowRe =
    Regex @"^(near|witness|exactmid|mid) .*bits ([0-9a-f]{8}) ([0-9a-f]{8})( .*)? cr ([0-9a-f]{8})( |$)"

let sampleRe = Regex @"^sample ([0-9a-f]{8}) ([0-9a-f]{8}) ([0-9a-f]{8})$"
let distrustRe = Regex @"^(ENUMERATION ERROR|FILTER MISMATCH|undecided) "
// Each worker's `rows worker <w>: <kind> <n> ...`, and then the parent's `rows complete: workers <count>`.
let totalsRe = Regex @"^rows worker (\d+):((?: [a-z]+ \d+)+)$"
let completeRe = Regex @"^rows complete: workers (\d+)$"
let hex (s: string) : uint32 = Convert.ToUInt32(s, 16)

let mutable failed = false

let fail (message: string) : unit =
    printfn "%s" message
    failed <- true

/// Each pair's reference answer, from whichever line gave it first.
let references = Dictionary<string, string>()
/// Per kind: the pairs checked, and how many of them powSingle got wrong. A pair is checked once per kind.
let counts = Dictionary<string, int * int>()
let checkedPairs = HashSet<string>()

let increment (d: Dictionary<string, int64>) (key: string) (by: int64) : unit =
    d.[key] <-
        (match d.TryGetValue key with
         | true, n -> n
         | false, _ -> 0L)
        + by

let check (kind: string) (xb: string) (yb: string) (cr: string) : unit =
    match references.TryGetValue(xb + yb) with
    | true, earlier when earlier <> cr -> fail (sprintf "CONFLICTING REFERENCES x=%s y=%s: %s and %s" xb yb earlier cr)
    | true, _ -> ()
    | false, _ -> references.[xb + yb] <- cr

    if checkedPairs.Add(kind + xb + yb) then
        let x = BitConverter.UInt32BitsToSingle(hex xb)
        let y = BitConverter.UInt32BitsToSingle(hex yb)
        let got = BitConverter.SingleToUInt32Bits(CorrectlyRounded.powSingle x y)
        let wrong = got <> hex cr

        let total, bad =
            match counts.TryGetValue kind with
            | true, v -> v
            | false, _ -> 0, 0

        counts.[kind] <- (total + 1, bad + (if wrong then 1 else 0))

        if wrong then
            fail (sprintf "WRONG %s x=%s y=%s cr=%s powSingle=%08x" kind xb yb cr got)

let files = fsi.CommandLineArgs |> Array.skip 1

if files.Length = 0 then
    fail "No probe output named: there is nothing to check."

for file in files do
    let rows = Dictionary<string, int64>()
    // The midpoint enumeration visits each pair once, so a repeated one would let a copy stand in for a missing one.
    let midPairs = HashSet<string>()
    let totals = Dictionary<string, int64>()
    let workersReporting = List<int>()
    let mutable workerCount: int option = None

    for line in IO.File.ReadLines file do
        let kind = line.Split(' ').[0]

        if distrustRe.IsMatch line then
            fail (sprintf "REFERENCE NOT TRUSTED in %s: %s" file line)
        elif rowKinds.Contains kind then
            increment rows kind 1L
            let m = rowRe.Match line
            let s = sampleRe.Match line

            if
                m.Success
                && kind = "mid"
                && not (midPairs.Add(m.Groups.[2].Value + m.Groups.[3].Value))
            then
                fail (sprintf "DUPLICATE in %s: %s" file line)

            if m.Success && m.Groups.[1].Value = kind then
                check kind m.Groups.[2].Value m.Groups.[3].Value m.Groups.[5].Value
            elif s.Success then
                check kind s.Groups.[1].Value s.Groups.[2].Value s.Groups.[3].Value
            else
                fail (sprintf "MALFORMED in %s: %s" file line)
        else
            let t = totalsRe.Match line
            let c = completeRe.Match line

            if t.Success then
                workersReporting.Add(int t.Groups.[1].Value)
                let fields = t.Groups.[2].Value.Trim().Split ' '

                for i in 0..2 .. fields.Length - 1 do
                    increment totals fields.[i] (int64 fields.[i + 1])
            elif c.Success then
                workerCount <- Some(int c.Groups.[1].Value)

    if rows.Count = 0 then
        fail (sprintf "NOTHING TO CHECK in %s" file)
    else
        match workerCount with
        | None -> fail (sprintf "INCOMPLETE %s: no `rows complete` record, so the search may not have finished" file)
        | Some n ->
            if List.sort (List.ofSeq workersReporting) <> [ 0 .. n - 1 ] then
                fail (
                    sprintf
                        "INCOMPLETE %s: totals from workers %A, but the search ran %d"
                        file
                        (List.sort (List.ofSeq workersReporting))
                        n
                )

        for k in Set.union (set rows.Keys) (set totals.Keys) do
            let seen =
                match rows.TryGetValue k with
                | true, n -> n
                | false, _ -> 0L

            let declared =
                match totals.TryGetValue k with
                | true, n -> n
                | false, _ -> 0L

            if seen <> declared then
                fail (sprintf "INCOMPLETE %s: %d %s lines, but the probe printed %d" file seen k declared)

for kv in counts do
    printfn "%s: %d checked, %d wrong" kv.Key (fst kv.Value) (snd kv.Value)

exit (if failed then 1 else 0)
