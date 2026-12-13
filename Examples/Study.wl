(* Load each study in a fresh kernel. Only show[] writes result lines. *)
studyDir = DirectoryName[ExpandFileName[$InputFileName]];
Get[FileNameJoin[{studyDir, "..", "AutoSym.wl"}]];
Get[FileNameJoin[{studyDir, "Models.wl"}]];
snegfermionoperators[d, f];
snegspinlessfermionoperators[c];
snegrealconstants[u, v, w, x, y, j, gap, phi, wn, ws];

show[label_, value_] := WriteString["stdout", label, ": ",
  ToString[value, InputForm, PageWidth -> Infinity], "\n"];
SetAttributes[require, HoldFirst];
require[test_] := If[!TrueQ[test],
  WriteString["stderr", "Failed: ", ToString[HoldForm[test], InputForm], "\n"];
  Exit[1]];

(* Full occupation matrices, independently of the Majorana search. *)
matrix[op_, levels_] := Block[{BASIS}, Module[{states},
  states = nonebasisvc[levels][[1,2]];
  Normal[matrixrepresentationvcsparse[op, states]]
]];

(* Select an actual element of the discovered group by its field images. *)
unitary[group_, rules_] := With[{m = group["Modes"]},
  SelectFirst[DiscreteSymmetryElements[group],
    !#["Antiunitary"] && (m /. #["Rules"]) === (m /. rules) &]];
