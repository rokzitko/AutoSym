Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = d /@ Range[3];
h = Total[HubbardAtom[#, 3] & /@ levels] +
  hop[d[1], d[2]] + hop[d[2], d[3]] + genhop[x + I, d[3], d[1]];
scan = FindSymmetryEnhancements[h, levels, x];
show["Generic dimension", scan["GenericDimension"]];
show["Enhanced {x, dim}", Lookup[#, {"Value", "Dimension"}] & /@
  scan["Enhancements"]];
hd = (h /. x -> 0) + 2/5 (Total[number[levels]] - 3);
eta = {1, -1, 1} . isospinplus[levels];
raised = FindEigenoperators[hd, levels, "Frequency" -> 4/5];
show["Raising space dimension", raised["Dimension"]];
show["Pair ladder", Expand[komutator[hd, eta] - 4/5 eta] === 0];

(* Checks *)
require[Lookup[scan["Enhancements"], "Value"] === {0}];
require[raised["Dimension"] == 1];
require[Expand[komutator[hd, eta] - 4/5 eta] === 0];
require[Expand[komutator[eta, conj[eta]] - Total[number[levels]] + 3] === 0];
require[!ConservedQ[h /. x -> 1, eta]];
extended = hd + hop[d[1], f[]] + 2/5 (number[f[]] - 1);
ladder = eta - isospinplus[f[]];
require[Expand[komutator[extended, ladder] - 4/5 ladder] === 0];
require[Expand[komutator[extended - 2/5 number[f[]], ladder] -
  4/5 ladder] =!= 0];
