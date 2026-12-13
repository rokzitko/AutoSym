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

(* Invert the Wigner-Eckart expansion with 3j symbols, then rotate the
   resulting copy matrices back into the original SNEG Fock basis. *)
reconstructsQ[basis_, op_, elements_] := Block[{BASIS}, Module[
  {multiplets = basis["Multiplets"], direct, reconstructed, bra, ket, mb, mk, t, cg},
  makebasis[basis["Levels"]];
  direct = Normal[matrixrepresentationvcsparse[op, basis["FockStates"]]];
  reconstructed = ConstantArray[0, Dimensions[direct]];
  Do[
    bra = multiplets[[r["Bra"]]]; ket = multiplets[[r["Ket"]]];
    Do[
      mb = bra["Projections"][[s]]; mk = mb - r["Component"];
      t = FirstPosition[ket["Projections"], mk, Missing[], {1}];
      If[MissingQ[t], Continue[]];
      cg = Product[With[{j = ket["Spins"][[a]], k = r["Ranks"][[a]], l = bra["Spins"][[a]]},
        (-1)^(j-k+mb[[a]]) Sqrt[2 l+1] ThreeJSymbol[
          {j,mk[[a]]}, {k,r["Component"][[a]]}, {l,-mb[[a]]}]], {a, Length[mb]}];
      reconstructed += cg Transpose[bra["Vectors"][[s]]] . r["Matrix"] .
        Conjugate[ket["Vectors"][[First[t]]]],
      {s, bra["Dimension"]}],
    {r, elements}];
  AllTrue[Flatten[Simplify[reconstructed - direct]], # === 0 &]
]];

files = FileNames["*.wlt", FileNameJoin[{root, "Tests"}]];
report = TestReport[files, ProgressReporting -> False];
Scan[Function[t, If[t["Outcome"] =!= "Success",
  Print[t["TestID"], ": expected ", t["ExpectedOutput"], ", got ",
    t["ActualOutput"], " ", t["ActualMessages"]]]], Values[report["TestResults"]]];
WriteString["stdout", report["TestsSucceededCount"], " passed, ", report["TestsFailedCount"], " failed.\n"];
Exit[If[TrueQ[report["ReportSucceeded"] && report["TestsSucceededCount"] > 0], 0, 1]];
