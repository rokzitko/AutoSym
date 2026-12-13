Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[], f[1], f[2]};
local = HubbardAtom[d[], 10, 1/3] + Sum[
  HubbardAtom[f[i], 6, 1/5] - bcs[f[i]]/2, {i, 2}];
left = spinspin[d[], f[1]]; right = spinspin[d[], f[2]];
corr = spinspin[f[1], f[2]];
h = local + (1+x) left + (1-x) right + j corr;
group = FindDiscreteSymmetries[h /. {j -> 1/2, x -> 0}, levels];
swap = unitary[group, {f[a_,i_,s_] :> f[a,3-i,s]}];
lift = ManyBodySymmetry[group, swap];
{sx, sy, sz, ss} = manyspin[levels];
penalty = Total[isozsq /@ levels] + pow[sz-1/2, 2] + ss - 3/4;
rows = Orthogonalize[NullSpace[matrix[penalty, levels]]];
restrict[m_] := rows . m . Transpose[rows];
{labels, vMirror} = Eigensystem[restrict[lift["Matrix"]]];
rows = (Normalize /@ vMirror[[Ordering[labels]]]) . rows;
block = Simplify[restrict[matrix[h, levels]]];
show["Mirror eigenvalues", Sort[labels]];
show["Spin correlations", Simplify[Diagonal[restrict[matrix[corr, levels]]]]];
show["Doublet energies at symmetry", Diagonal[block /. x -> 0]];
show["Gap squared", Factor[Tr[block]^2 - 4 Det[block]]];

(* Checks *)
require[Sort[labels] === {-1,1}];
require[Expand[SymmetryAction[h, swap] - (h /. x -> -x)] === 0];
require[ConservedQ[h, ss] && AllTrue[levels, ConservedQ[h, isozsq[#]] &]];
require[Diagonal[restrict[matrix[corr, levels]]] == {1/4,-3/4}];
require[Simplify[Tr[block]^2 - 4 Det[block] == (1-j)^2 + 3 x^2]];
require[Count[Eigenvalues[matrix[h /. {j -> 1, x -> 0}, levels]], -3/4] == 4];
require[Min[Eigenvalues[matrix[h /. {j -> 1/2, x -> 0}, levels]]] == -7/8];
