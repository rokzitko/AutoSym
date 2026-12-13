(* Optional integration test. Use a SYM_ALL build of nrg, either on PATH
   or specified by the absolute path in NRG_EXECUTABLE. *)
root = DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
Get[FileNameJoin[{root, "AutoSym.wl"}]];
Get[FileNameJoin[{root, "Examples", "Models.wl"}]];
snegfermionoperators[d, f];
exe = Replace[Environment["NRG_EXECUTABLE"], $Failed -> "nrg"];

(* Resolve the full SNEG matrix by occupations. Compare the energy of
   every state, expanding each solver multiplet into its z projections.
   The P label picks up a factor -(-1)^Q_shell at each iteration. *)
compare[seed_, {h_, levels_}, step_, flow_, custom_] := Block[{BASIS}, Module[
  {labels = seed["QuantumNumbers"], states, mat, key, groups, direct, expand, actual,
   qsq, rho, temperature = N[3^(3/4-step/2)]},
  states = nonebasisvc[levels][[1,2]];
  mat = N[Normal[matrixrepresentationvcsparse[h, states]]];
  key[ket_] := Module[{occ = List @@ ket, q, m},
    q = Total[occ] - Length[levels];
    m = Total[occ[[1;; ;;2]]] - Total[occ[[2;; ;;2]]];
    labels /. {"Q" -> q, "II" -> q, "SS" -> m, "P" -> (-1)^(q+step+1),
      "SSZ" -> If[StringEndsQ[seed["SymmetryType"], "Z4"], Mod[m+1, 4], m+1]}
  ];
  groups = GroupBy[Range[Length[states]], key[states[[#]]] &];
  direct = Sort[Join @@ KeyValueMap[Function[{label, ids},
    Append[label, #] & /@ Eigenvalues[mat[[ids,ids]]]], groups]];
  expand[{energy_, qn__}] := Append[#, energy] & /@ Tuples[MapThread[
    If[MemberQ[{"II","SS"}, #1], Range[1-#2, #2-1, 2], {#2}] &, {labels, {qn}}]];
  actual = Sort[Join @@ (expand /@ flow)];
  If[Most /@ actual =!= Most /@ direct, Print["Inconsistent quantum numbers"]; Return[$Failed]];
  qsq = matrixrepresentationvcsparse[isozsq[First[levels]], states];
  rho = MatrixExp[-mat/temperature];
  Abs[{Max[Abs[actual[[All,-1]] - direct[[All,-1]]]], First[custom]-temperature,
    Last[custom] - Tr[rho . qsq]/Tr[rho]}]
]];

check[type_, h_, levels_, ends_, chain_, tables_, steps_, polarized_:False] := Module[
  {seed, dir = CreateDirectory[], file, fail, result, models, flow, custom, errors},
  file[name_] := FileNameJoin[{dir, name}];
  fail[] := (Print[type, " failed; inputs and output in ", dir]; Exit[1]);
  seed = NRGSeed[NRGSymmetry[h, levels, ends, "Chain" -> chain,
    "SymmetryType" -> type, "Polarized" -> polarized]];
  If[!AssociationQ[seed] || ExportNRGData[file["data"], seed, tables,
      "Lambda" -> 3, "Discretization" -> "Y", "z" -> 3/4, "BandRescale" -> 3/2,
      "Scalars" -> <|"Qsq" -> isozsq[First[levels]]|>] =!= file["data"], fail[]];
  Export[file["param"], StringRiffle[{"[param]", "symtype=" <> type, "Lambda=3", "discretization=Y",
    "z=0.75", "bandrescale=1.5", "polarized=" <> If[polarized, "true", "false"],
    "keep=512", "dumpannotated=512", "dumpgroups=false", "dumpscaled=false", "dumpabs=true",
    "dumpprecision=16", "ops=Qsq", "prec_custom=16", "width_custom=24", ""}, "\n"], "Text"];
  result = RunProcess[{exe}, ProcessDirectory -> dir];
  If[!AssociationQ[result] || result["ExitCode"] =!= 0 || !FileExistsQ[file["DONE"]],
    Print[result]; fail[]];
  models = FoldList[{#1[[1]] + #2[[1]], Join[#1[[2]], #2[[2]]]} &, {h, levels}, steps];
  flow = ImportString[#, "Table"] & /@ StringSplit[Import[file["annotated.dat"], "Text"], "\n\n"];
  custom = Drop[Import[file["custom"], "Table"], 2];
  If[Length[flow] != Length[models] || Dimensions[custom] =!= {Length[models],2}, fail[]];
  errors = MapThread[compare[seed, ##] &, {models, Range[0,Length[steps]], flow, custom}];
  If[!MatrixQ[errors, NumericQ], fail[]];
  WriteString["stdout", type, " max errors {energy, T, <Qsq>}: ",
    ToString[Max /@ Transpose[errors], InputForm], "\n"];
  If[!TrueQ[Max[errors] < 10^-11], fail[]];
  DeleteDirectory[dir, DeleteContents -> True]
];

levels = {d[], f[0]};
h = AndersonZBW[d[], f[0], 3, 1];
bond = hop[f[0],f[1]]/2;
ph = "ParticleHoleSymmetric";
sc = "Superconducting";
check["ISO", h, levels, {f[0]}, ph, <|"Xi" -> {{1/2,1/3}}|>,
  {{bond, {f[1]}}, {hop[f[1],f[2]]/3, {f[2]}}}];
Do[check[type, h, levels, {f[0]}, ph, <|"Xi" -> {{1/2}}|>, {{bond, {f[1]}}}],
  {type, {"ISOSZ","SU2"}}];
check["ISO2", h, levels, levels, ph, <|"Xi" -> {{1/3},{1/2}}|>,
  {{hop[d[],d[1]]/3 + bond, {d[1],f[1]}}}];
check["QS", h, levels, {f[0]}, "Normal", <|"Xi" -> {{1/2}}, "Zeta" -> {{-1/4}}|>,
  {{bond - (number[f[1]]-1)/4, {f[1]}}}];

flip = nc[spinplus[d[]],spinplus[f[0]]];
split = <|"Xi" -> {{1/3},{1/2}}, "Zeta" -> {{-1/4},{1/5}}|>;
axial = hop[f[0],f[1],UP]/3 + hop[f[0],f[1],DO]/2 -
  (number[f[1],UP]-1/2)/4 + (number[f[1],DO]-1/2)/5;
check["QSZ", h, levels, {f[0]}, "Normal", split, {{axial, {f[1]}}}, True];
check["QSZ4", flip+conj[flip], levels, {f[0]}, "Normal", split, {{axial, {f[1]}}}, True];
check["U1", spiny[d[]]+hop[d[],f[0]], levels, {f[0]}, "Normal", split, {{axial, {f[1]}}}, True];

gap = 1/5-I/7;
paired = HubbardAtom[f[0], 3] + bcs[(3+4I)/5, f[0]];
check["SPSU2", paired, {f[0]}, {f[0]}, sc, <|"Xi" -> {{1/2}}, "Delta" -> {{gap}}|>,
  {{bond + bcs[gap,f[1]], {f[1]}}}];
polarizedSC[type_, model_, orbitals_] := check[type, model, orbitals, {f[0]}, sc,
  Append[split, "Delta" -> {{gap}}], {{axial + bcs[gap,f[1]], {f[1]}}}, True];
polarizedSC["SPU1", paired, {f[0]}];
polarizedSC["SPZ4", flip+conj[flip], levels];
polarizedSC["P", paired + spinx[f[0]]/2, {f[0]}];
Exit[0];
