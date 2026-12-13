Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[], f[]};
double = hubbard[d[]];
dual = 1 - 2 double;
h = HubbardAtom[d[], u] + Sum[
  nc[1 - x number[d[], 1-s], hop[d[], f[], s]], {s, {UP, DO}}];
show["Projector conserved at x=0,1,2",
  Table[ConservedQ[h /. x -> a, double], {a, 0, 2}]];
show["Reflection", Expand[nc[dual, h, dual] - (h /. x -> 2-x)] === 0];
charges = FindConservedOperators[h /. {x -> 1, u -> 3}, levels, 4];
show["Even integrals through degree four", charges["Dimension"]];
h2 = h /. {x -> 2, u -> 0};
dressed = nc[1 - 2 number[d[], DO], d[CR, UP]] + f[CR, UP];
search[k_] := FindEigenoperators[h2, levels, k,
  "Parity" -> -1, "Frequency" -> 1];
show["Linear, up to cubic at +1", {search[1]["Dimension"],
  search[3]["Dimension"]}];

(* Checks *)
require[Expand[pow[dual, 2]] === 1];
require[Expand[nc[dual, h, dual] - (h /. x -> 2-x)] === 0];
require[Expand[komutator[h, double] -
  (1-x) komutator[hop[d[], f[]], double]] === 0];
rows = Flatten[matrix[#, levels]] & /@ charges["Operators"];
require[MatrixRank[Append[rows, Flatten[matrix[double - 1/4, levels]]]] ==
  charges["Dimension"]];
require[Expand[komutator[h2, dressed] - dressed] === 0];
require[Expand[antikomutator[dressed, conj[dressed]]] === 2];
require[search[1]["Dimension"] == 0 && search[3]["Dimension"] > 0];
require[!ConservedQ[h /. x -> 2, double]];
