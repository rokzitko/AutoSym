Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[1], d[2]};
{sx, sy, sz, ss} = manyspin[levels];
anis = 3 pow[sz, 2] + x (pow[sx, 2] - pow[sy, 2]);
h = anis - 5 ss + HubbardAtom[d[1], 14, 1/5] +
  HubbardAtom[d[2], 22, 1/3];
scan = FindSymmetryEnhancements[h, levels, x];
show["Enhanced E", Sort[Lookup[scan["Enhancements"], "Value"]]];
show["Axes at E=-D,0,D", Table[ConservedQ[h /. x -> e, axis],
  {e, {-3, 0, 3}}, {axis, {sx, sy, sz}}]];
t = matrix[ss, levels];
triplet = Orthogonalize[NullSpace[t - 2 IdentityMatrix[16]]];
project[op_] := triplet . matrix[op, levels] . Transpose[triplet];
{energies, vec} = Eigensystem[project[anis /. x -> 1]];
vec = Normalize /@ vec[[Ordering[energies]]];
show["Triplet energies", Sort[energies]];
lines = (Abs[vec . project[#] . First[vec]]^2 &) /@ {sx, sy, sz};
show["Weights from ground state (x,y,z)", lines];
extra = {spinx[d[1]] - spinx[d[2]], spiny[d[1]] - spiny[d[2]]};
show["{integral, preserves spin} at -7,+7", MapThread[
  {ConservedQ[h /. x -> #1, #2], ConservedQ[ss, #2]} &,
  {{-7, 7}, extra}]];

(* Checks *)
require[Sort[energies] === {0, 2, 4}];
require[lines === {{0,0,1},{0,1,0},{0,0,0}}];
require[ConservedQ[h, ss]];
require[Sort[Lookup[scan["Enhancements"], "Value"]] === {-7,-3,0,3,7}];
require[And @@ MapThread[ConservedQ[h /. x -> #1, #2] &&
  !ConservedQ[ss, #2] && project[#2] == ConstantArray[0, {3,3}] &,
  {{-7,7}, extra}]];
group = FindDiscreteSymmetries[h /. x -> 1, levels];
rz = unitary[group, {d[a_,i_,s_] :> I (1-2 a) (2 s-1) d[a,i,s]}];
require[Expand[SymmetryAction[sx, rz] + sx] === 0];
require[Expand[SymmetryAction[sz, rz] - sz] === 0];
require[Sort[Eigenvalues[project[h /. x -> 1]]] == {-10,-8,-6}];
