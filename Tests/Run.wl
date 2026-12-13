(* Run in a fresh kernel: math -noinit -noprompt -script Tests/Run.wl *)
root = DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
Get[FileNameJoin[{root, "AutoSym.wl"}]];
Get[FileNameJoin[{root, "Examples", "Models.wl"}]];

snegfermionoperators[d, f];
snegspinlessfermionoperators[c];
snegspinoperators[{s, 1/2}];
snegrealconstants[u, v, x, y, j, gap, phi, wn, ws, lambda, tau];
snegcomplexconstants[z];

summary[r_Association] := Lookup[r, {"Dimension", "Rank", "LieAlgebra"}];
conserved[h_, r_] := AllTrue[r["Generators"],
  Expand[conj[#] - #] === 0 && ConservedQ[h, #] &];

files = FileNames["*.wlt", FileNameJoin[{root, "Tests"}]];
report = TestReport[files, ProgressReporting -> False];
Scan[Function[t, If[t["Outcome"] =!= "Success",
  Print[t["TestID"], ": expected ", t["ExpectedOutput"], ", got ",
    t["ActualOutput"], " ", t["ActualMessages"]]]], Values[report["TestResults"]]];
WriteString["stdout", report["TestsSucceededCount"], " passed, ", report["TestsFailedCount"], " failed.\n"];
Exit[If[TrueQ[report["ReportSucceeded"] && report["TestsSucceededCount"] > 0], 0, 1]];
