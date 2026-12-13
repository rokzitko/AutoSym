Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[], c[]};
realPart[a_] := (a + conj[a])/Sqrt[2];
imagPart[a_] := (a - conj[a])/(I Sqrt[2]);
edge = {realPart[c[AN]], imagPart[c[AN]]};
dot = {d[AN, UP], d[AN, DO]};
dark = realPart /@ dot;
link = I Total[MapThread[nc, {edge, imagPart /@ dot}]];
h = HubbardAtom[d[], u, x] + link;
charge = I nc[dark[[2]], dark[[1]]];
show["Spin plus isospin", Expand[charge - spiny[d[]] -
  isospiny[d[]]] === 0];
cases = {link, h /. {u -> 3, x -> 0}, h /. {u -> 3, x -> 1}};
counts = Table[{FindConservedOperators[k, levels, 1,
  "Parity" -> -1]["Dimension"], ConservedQ[k, charge]}, {k, cases}];
show["{linear zero modes, conserved bilinear}", counts];

(* Checks *)
require[counts === {{2, True}, {0, True}, {0, False}}];
require[Expand[charge - spiny[d[]] - isospiny[d[]]] === 0];
require[Expand[pow[charge, 2] - 1/4] === 0];
require[ConservedQ[h /. x -> 0, charge]];
require[AllTrue[dark, !ConservedQ[h /. x -> 0, #] &]];
require[ConservedQ[(h /. x -> 0) + spiny[d[]], charge]];
require[!ConservedQ[h /. x -> 0, spiny[d[]]]];
require[!ConservedQ[(h /. x -> 0) + spinz[d[]], charge]];
