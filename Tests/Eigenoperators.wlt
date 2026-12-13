VerificationTest[
  Module[{levels = {d[],f[1]}, h, r, fixed, zero, eta, op, pair},
    h = HubbardAtom[d[],u,x] + HubbardAtom[f[1],u,x] + v hop[d[],f[1]];
    r = FindEigenoperators[h, levels];
    fixed = FindEigenoperators[h, levels, 2, "Parity" -> 1, "Frequency" -> 2 x];
    zero = FindEigenoperators[h, levels, 2, "Parity" -> 1, "Frequency" -> 0];
    eta = isospinplus[d[]] - isospinplus[f[1]];
    op = First[fixed["Operators"]];
    pair = nc[d[CR,DO],d[CR,UP]];
    {Sort[r["Frequencies"]] == Sort[{-2 x,2 x,0,0,0,0}], Union[r["Parities"]],
     fixed["Dimension"], Expand[op Coefficient[eta,pair] - eta Coefficient[op,pair]] === 0,
     Expand[komutator[h,op] - 2 x op] === 0,
     zero["Coefficients"] == FindConservedOperators[h, levels, 2]["Coefficients"],
     FindEigenoperators[h + y number[d[]], levels, 2, "Frequency" -> 2 x]["Dimension"]}],
  {True, {1}, 1, True, True, True, 0},
  TestID -> "Staggered eta ladders at +/-2x for arbitrary U and hopping; break by unequal detuning"]

VerificationTest[
  Module[{levels = {c[1],c[2]}, t, h, r, states, differences},
    t = nc[c[CR,1], c[AN,2]];
    h = (1+I) t + (1-I) conj[t] + 3 nc[number[c[1]],number[c[2]]];
    r = FindEigenoperators[h, levels, All];
    (* Vacuum, double occupancy, and the two one-particle eigenstates.
       Remove just the identity from the full set of matrix units. *)
    states = {{0,1},{3,1},{-Sqrt[2],-1},{Sqrt[2],-1}};
    differences = Flatten[Table[{a[[1]]-b[[1]], a[[2]] b[[2]]}, {a,states}, {b,states}], 1];
    {MatrixRank[r["Coefficients"]],
     Sort[Transpose[{r["Frequencies"],r["Parities"]}]] == Sort[DeleteCases[differences,{0,1},{1},1]],
     And @@ MapThread[Simplify[Expand[komutator[h,#1] - #2 #1]] === 0 &,
       {r["Operators"],r["Frequencies"]}],
     FindEigenoperators[h, levels, 1]["Dimension"],
     FindEigenoperators[h, levels, 1, "Frequency" -> 3/2+Sqrt[2]]["Dimension"]}],
  {15, True, True, 0, 0},
  TestID -> "Complex interacting dimer: all parity-resolved energy differences; projected linear modes are spurious"]

VerificationTest[
  Module[{levels = c /@ Range[3], n, t, h, dressed, r, fixed},
    n = number /@ levels;
    t = (1+I) nc[c[CR,2],c[AN,3]];
    h = 7 n[[1]] + 2 n[[2]] + 3 n[[3]] + nc[1-2 n[[1]],t+conj[t]];
    dressed = nc[1-2 n[[2]], c[CR,1]];
    r = FindEigenoperators[h, levels, 3, "Parity" -> -1];
    fixed = FindEigenoperators[h, levels, 3, "Parity" -> -1, "Frequency" -> 7];
    {FindEigenoperators[h, levels, 1]["Dimension"], Union[r["Degrees"]],
     Count[r["Frequencies"],7], fixed["Dimension"],
     Expand[komutator[h,dressed] - 7 dressed] === 0,
     AllTrue[fixed["Operators"], Expand[komutator[h,#] - 7 #] === 0 &],
     And @@ MapThread[Expand[komutator[h,#1] - #2 #1] === 0 &, {r["Operators"],r["Frequencies"]}]}],
  {0, {3}, 3, 3, True, True, True},
  TestID -> "Correlated hopping: degenerate cubic ladders without any linear eigenoperator"]

VerificationTest[
  Module[{levels = {c[1],c[2]}, r, h, original = makebasis[{d[5]}]},
    h = x number[c[1]];
    r = FindEigenoperators[h, levels, All, "Frequency" -> x];
    {Sort[r["Degrees"]], Sort[r["Parities"]], FindEigenoperators[0, {c[]}]["Frequencies"],
     FindEigenoperators[1, {}, All]["Dimension"], FindEigenoperators[h, levels, 0]["Dimension"],
     FindEigenoperators[h, levels, 1, "Parity" -> 1]["Operators"], BASIS === original}],
  {{1,2,2,3}, {-1,-1,1,1}, {0,0,0}, 0, 0, {}, True},
  TestID -> "Resolve degrees and parities in one eigenspace; constants and empty trial spaces"]

VerificationTest[
  Quiet[{
    FindEigenoperators[0, {c[]}, -1], FindEigenoperators[0, {c[]}, "Parity" -> 0],
    FindEigenoperators[0, {c[]}, "Frequency" -> z], FindEigenoperators[0, {c[]}, "Frequency" -> I],
    FindEigenoperators[0, {c[]}, "Frequency" -> 1.], FindEigenoperators[0, {c[]}, "MaxWords" -> 2],
    FindEigenoperators[1.2 number[c[]], {c[]}], FindEigenoperators[c[CR], {c[]}]}],
  ConstantArray[$Failed, 8], TestID -> "Reject invalid eigenoperator searches and inexact or nonreal frequencies"]
