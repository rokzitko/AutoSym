Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

dots = c /@ Range[3]; bath = c /@ Range[4, 6];
levels = Join[dots, bath];
n = number /@ dots;
atom = -Total[n] + 2 Total[nc @@@ Subsets[n, {2}]];
r = FindSymmetries[atom, dots];
show["Atomic algebra", r["LieAlgebra"]];
content = Sort[Function[m,
  {First[Cases[m["States"], vc[a__] :> Total[{a}], Infinity]],
    m["Dimension"], m["DynkinLabels"]}] /@ IrrepDecomposition[r]];
show["{N, dimension, labels}", content];
links = Table[hop[c[i], c[i+3]], {i, 3}];
h = atom + Total[links];
dims = Table[FindSymmetries[h + perturb, levels]["Dimension"],
  {perturb, {0, nc[n[[1]], n[[2]]], links[[3]], {0,1,2} . links}}];
show["Dimensions with perturbations", dims];

(* Checks *)
require[content[[All, 1;;2]] === {{0,1},{1,3},{2,3},{3,1}}];
require[Sort[content[[2;;3,3]]] === {{0,1},{1,0}}];
require[Sort[Eigenvalues[matrix[atom, dots]]] === {-1,-1,-1,0,0,0,0,3}];
require[dims === {9,5,5,3}];
transfer = nc[c[CR,1], c[AN,3]] + nc[c[CR,4], c[AN,6]];
require[ConservedQ[h, transfer] && !ConservedQ[h + links[[3]], transfer]];
