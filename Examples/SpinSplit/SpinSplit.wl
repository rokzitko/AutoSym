Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[], f[]};
h0 = AndersonZBW[d[], f[], 4, 5/6, 0, 2];
sz = spinz[d[]] + spinz[f[]];
raise = spinplus[d[]] + spinplus[f[]];
h = h0 + sz/3 + x spinz[d[]];
counts = Table[FindEigenoperators[h /. x -> a, levels, 2,
  "Parity" -> 1, "Frequency" -> 1/3]["Dimension"], {a, {0, 1/7}}];
show["Larmor ladders: uniform, unequal", counts];
ids = Flatten[Position[Diagonal[matrix[sz, levels]], 1/2]];
block[op_] := matrix[op, levels][[ids, ids]];
{es, vs} = Eigensystem[block[h0]];
ket = Normalize[vs[[First[Ordering[es]]]]];
weights = Simplify[2 ket . block[spinz[#]] . ket & /@ levels];
show["Lowest doublet energy", Min[es]];
show["Dot and host splitting fractions", weights];

(* Checks *)
require[counts === {1, 0}];
require[Expand[komutator[h, raise] - raise/3 - x spinplus[d[]]] === 0];
require[weights == {25/26, 1/26} && Min[es] == -13/6];
require[Min[Eigenvalues[matrix[h0, levels]]] == Min[es]];
require[!ConservedQ[h0, spinz[d[]]] && ConservedQ[h, sz]];
