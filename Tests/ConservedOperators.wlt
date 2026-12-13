VerificationTest[
  Module[{levels = c /@ Range[3], t, h, r, mixed},
    t = nc[c[CR,1], c[AN,2]];
    h = u nc[number[c[1]], number[c[3]]] + z t + conj[z] conj[t];
    r = FindConservedOperators[h, levels];
    mixed[row_] := Union[Pick[Length /@ r["Words"], (# =!= 0 &) /@ row]] === {2,4};
    {Count[r["Degrees"], 2], FindSymmetries[h, levels, "Classify" -> False]["Dimension"], r["Dimension"],
     AnyTrue[r["Coefficients"], mixed], AllTrue[r["Operators"], ConservedQ[h, #] &]}],
  {2, 2, 8, True, True},
  TestID -> "Complex symbolic hopping: mixed quadratic and quartic integrals vs SNEG"]

VerificationTest[
  Module[{levels = {d[], f[]}, h, r, counts, original = makebasis[{d[5]}]},
    h = AndersonZBW[d[], f[], 3, 1];
    r = FindConservedOperators[h, levels, All, "Parity" -> All, "ReduceProducts" -> True];
    counts = CommutantDimensions[h, levels];
    {Counts[r["Degrees"]], r["Degrees"][[r["RemainderIndices"]]],
     Lookup[counts, {"Dimension", "OddDimension", "DistinctEnergies"}], BASIS === original}],
  {<|2 -> 6, 4 -> 22, 6 -> 22, 8 -> 1|>, {2,2,2,2,2,2}, {51,0,6}, True},
  TestID -> "Anderson: H, spin and isospin generate the entire many-body commutant"]

VerificationTest[
  Module[{levels = c /@ Range[4], n, h, transfer, r, degrees, amplitudes, detuned},
    n = number /@ levels;
    h = {1,3,5,7} . n + pow[Total[n], 2] - Total[n];
    (* Only |1001> and |0110> are degenerate. The two off-diagonal
       Hermitian matrices in that doublet are quartic pair transfers. *)
    transfer = nc[c[CR,1], c[CR,4], c[AN,2], c[AN,3]];
    r = FindConservedOperators[h, levels, "ReduceProducts" -> True];
    degrees = r["Degrees"][[r["RemainderIndices"]]];
    amplitudes = ReIm[Coefficient[#, transfer]] & /@ Pick[r["Remainder"], degrees, 4];
    detuned = FindConservedOperators[h + Last[n]/2, levels, "ReduceProducts" -> True];
    {r["Dimension"], degrees, MatrixRank[amplitudes], ConservedQ[h, transfer],
     AllTrue[r["Remainder"], ConservedQ[h, #] &], detuned["Dimension"], detuned["Remainder"]}],
  {12, {2,4,4}, 2, True, True, 10, {}},
  TestID -> "Pair transfer at resonance; all charges polynomial in H after detuning"]

VerificationTest[
  Module[{levels = c /@ Range[3], n, t, h, dressed, linear, r, counts},
    n = number /@ levels;
    t = (1+I) nc[c[CR,2], c[AN,3]];
    h = 2 n[[2]] + 3 n[[3]] + nc[1-2 n[[1]], t + conj[t]];
    dressed = nc[1-2 n[[2]], c[AN,1]];
    linear = FindConservedOperators[h, levels, 1, "Parity" -> -1];
    r = FindConservedOperators[h, levels, All, "Parity" -> -1, "ReduceProducts" -> True];
    counts = CommutantDimensions[h, levels];
    {linear["Dimension"], ConservedQ[h, c[AN,1]], ConservedQ[h, dressed],
     r["Degrees"], r["Degrees"][[r["RemainderIndices"]]],
     AllTrue[r["Operators"], Expand[conj[#] - #] === 0 && ConservedQ[h, #] &],
     Lookup[counts, {"EvenDimension", "OddDimension", "ParityPaired"}]}],
  {0, False, True, {3,3,3,3,3,3,5,5}, {3,3,3,3,3,3}, True, {7,8,True}},
  TestID -> "Correlated hopping: cubic zero mode without a conserved linear field"]

VerificationTest[
  Module[{levels = c /@ Range[3], h, r, counts},
    h = {1,Sqrt[2],1+Sqrt[2]} . (number /@ levels);
    r = FindConservedOperators[h, levels, All, "Parity" -> All];
    counts = CommutantDimensions[h, levels];
    {r["Dimension"], Count[r["Parities"], 1], Pick[r["Degrees"], r["Parities"], -1],
     Lookup[counts, {"Dimension", "EvenDimension", "OddDimension", "DistinctEnergies", "ParityPaired"}]}],
  {9, 7, {3,3}, {9,7,2,7,False}},
  TestID -> "One shared energy admits odd integrals without full parity pairing"]

VerificationTest[
  Module[{r, empty, original = makebasis[{d[5]}]},
    empty = FindConservedOperators[1, {}, All, "ReduceProducts" -> True];
    r = FindConservedOperators[0, {c[]}, All, "Parity" -> All, "ReduceProducts" -> True];
    {empty["Operators"], empty["Remainder"], CommutantDimensions[1, {}]["Dimension"],
     r["Degrees"], Last[r["Operators"]], r["RemainderIndices"],
     FindConservedOperators[0, {c[]}, 0]["Dimension"], BASIS === original}],
  {{}, {}, 0, {1,1,2}, number[c[]]-1/2, {1,2}, 0, True},
  TestID -> "No scalar generator; the two Majoranas generate the occupation"]

VerificationTest[
  Quiet[{
    FindConservedOperators[0, {c[]}, -1],
    FindConservedOperators[0, {c[]}, "Parity" -> 0],
    FindConservedOperators[0, c /@ Range[7]],
    FindConservedOperators[0, {c[]}, 2, "MaxWords" -> 2, "ReduceProducts" -> True],
    FindConservedOperators[c[CR] + c[AN], {c[]}],
    CommutantDimensions[0, {d[]}, "MaxModes" -> 1],
    CommutantDimensions[u number[d[]], {d[]}],
    CommutantDimensions[1.2 number[d[]], {d[]}]}],
  ConstantArray[$Failed, 8], TestID -> "Operator and spectrum search limits and input validation"]
