Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

grain = {f[1], f[2]}; levels = Prepend[grain, d[]];
ng = Total[number[grain]];
nt = number[d[]] + ng;
pair = Total[isospinplus[grain]];
base = HubbardAtom[d[], 5, 1/3] + hop[d[], f[1]] + hop[d[], f[2]];
h = base - nc[pair, conj[pair]] + 2 pow[ng - 2, 2];
bcsModel = base - Total[bcs /@ grain];
odd = (ng - hop @@ grain)/2;
blocked = 2 odd - pow[odd, 2];
split = h + number[f[1]] - number[f[2]];
table = Table[{FindSymmetries[k, levels]["Dimension"],
  ConservedQ[k, nt], ConservedQ[k, blocked], ConservedQ[k, odd]},
  {k, {h, split, bcsModel}}];
show["{dim, total N, blocked, odd N}", table];

(* Checks *)
require[table[[All, 2;;]] ===
  {{True,True,False},{True,False,False},{False,True,False}}];
require[Expand[pow[blocked, 2] - blocked] === 0];
require[ConservedQ[h, spinz[f[1]] + spinz[f[2]] + spinz[d[]]]];
require[!ConservedQ[h, ng] && !ConservedQ[h, isozsq[f[1]]]];
group = FindDiscreteSymmetries[h, levels];
swap = unitary[group, {f[a_,i_,s_] :> f[a,3-i,s]}];
require[Normal[ManyBodySymmetry[group, swap]["Matrix"]] ===
  matrix[1 - 2 blocked, levels]];
require[Tr[matrix[blocked, levels]] === 32];
