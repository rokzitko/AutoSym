Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Study.wl"}]];

levels = {d[1], d[2], f[]};
q[i_] := number[d[i]] - 1;
h = Sum[HubbardAtom[d[i], 4, 2/3] + hop[d[i], f[]], {i, 2}] +
  w nc[q[1], q[2]];
odd = (number[d[1]] + number[d[2]] - hop[d[1], d[2]])/2;
mirror = 1 - 4 odd + 2 pow[odd, 2];
scan = FindSymmetryEnhancements[h, levels, w];
show["Generic dimension", scan["GenericDimension"]];
show["Enhanced {W, dim}", Lookup[#, {"Value", "Dimension"}] & /@
  scan["Enhancements"]];
tests = Table[{ConservedQ[k, odd], ConservedQ[k, mirror]},
  {k, {h, h /. w -> 4, h + hop[d[2], f[]]}}];
show["{occupation, parity}", tests];

(* Checks *)
require[tests === {{False, True}, {True, True}, {False, False}}];
require[Expand[komutator[h, odd] -
  (w-4) komutator[nc[q[1], q[2]], odd]] === 0];
group = FindDiscreteSymmetries[h /. w -> 1, levels];
swap = unitary[group, {d[t_,i_,s_] :> d[t,3-i,s]}];
require[Normal[ManyBodySymmetry[group, swap]["Matrix"]] === matrix[mirror, levels]];
require[MemberQ[Lookup[scan["Enhancements"], "Value"], 4]];
