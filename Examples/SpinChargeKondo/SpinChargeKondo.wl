Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[1], d[2], f[0]};
h = HubbardAtom[d[1], 3] + HubbardAtom[d[2], -3] +
  hop[d[1], f[0]] + hop[d[2], f[0]];
group = FindDiscreteSymmetries[h, levels];
rules = {d[t_,i_,UP] :> d[t,3-i,UP],
  d[t_,i_,DO] :> d[1-t,3-i,DO],
  f[t_,i_,DO] :> (-1)^(i+1) f[1-t,i,DO]};
dual = unitary[group, rules];
sz = spinz[d[1]]; iz = (number[d[2]] - 1)/2;
mapped = Expand[SymmetryAction[sz, dual] - iz] === 0;
show["Local spin maps to isospin", mapped];
show["Parity sign", dual["ParitySign"]];
h2 = h + 2 hop[f[0], f[1]];
paired = {CommutantDimensions[h, levels]["ParityPaired"],
  CommutantDimensions[h2, Append[levels, f[1]]]["ParityPaired"]};
show["Paired with one, two bath sites", paired];

(* Checks *)
require[mapped && paired === {True, False} && dual["ParitySign"] === -1];
require[Expand[(h2 /. rules) - h2] === 0];
require[Expand[(h + sz /. rules) - h - iz] === 0];
require[Expand[(h + number[d[1]] /. rules) - h - number[d[1]]] =!= 0];
mat = Normal[ManyBodySymmetry[group, dual]["Matrix"]];
require[mat . matrix[h, levels] . Transpose[mat] == matrix[h, levels]];
require[mat . matrix[sz, levels] . Transpose[mat] == matrix[iz, levels]];
