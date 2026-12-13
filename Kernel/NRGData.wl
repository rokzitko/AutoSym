ExportNRGData::seed = "Expected an NRGSeed with consistent sector labels, energies and boundary matrices.";
ExportNRGData::tables = "Supply \"Xi\" and optional \"Zeta\" and \"Delta\" matrices with 1 to 999 columns, one per added site. Expected `1` rows for Xi and Zeta and `2` for Delta.";
ExportNRGData::chain = "The Wilson coefficients violate the `1` chain assumption of the seed.";
ExportNRGData::scale = "Use Lambda > 1, 0 < z <= 1, positive BandRescale and Discretization \"Y\", \"C\" or \"Z\".";
ExportNRGData::real = "Expected a finite real number representable in double precision, got `1`.";
ExportNRGData::names = "Supply associations of operators with distinct names starting with an ASCII letter and containing only letters, digits and underscores.";
ExportNRGData::scalar = "Operator `1` must be a Hermitian scalar of the selected symmetry.";
ExportNRGData::doublet = "Operator `1` must have the fermion transfers for `2` and be the highest component of every SU(2) doublet. For U1, SU2 and P specify the field explicitly.";
ExportNRGData::triplet = "Operator `1` must be the m=0 spin vector component for QS or SPSU2, or a transverse operator for QSZ, SPU1, QSZ4 or SPZ4.";
ExportNRGData::spin = "Triplet spectra are unavailable for `1`. For ISO or ISO2 choose QS, for ISOSZ choose QSZ. Use Scalars for symmetry-preserving spin components.";

(* Convert only at the data boundary. In particular subtract the ground
   energy before rounding, even for a large constant offset in H. *)
nrgReal[x_] := Module[{v = Quiet[N[N[x, 25]]]},
  If[!MatchQ[v, _Real?MachineNumberQ] || (v == 0 && !TrueQ[x == 0]),
    Message[ExportNRGData::real, x]; Throw[$Failed, invalid]];
  v
];
nrgValue[x_] := With[{a = nrgReal[Re[x]], b = nrgReal[Im[x]]},
  If[b == 0, a, Complex[a,b]]];
nrgText[x_Complex] := "(" <> nrgText[Re[x]] <> "," <> nrgText[Im[x]] <> ")";
nrgText[x_] := ToString[x, CForm];
nrgRow[row_] := StringRiffle[nrgText /@ row];

(* Ninit=0, substeps=false, data_has_rescaled_energies=true. The default
   solver divides Wilson terms by SCALE at the step where they enter. *)
nrgScale[lambda_, z_, scheme_, band_, n_] := Module[{prefactor, scale},
  If[!(lambda > 1 && 0 < z <= 1 && band > 0) || !StringQ[scheme] ||
     !MemberQ[{"Y","C","Z"}, scheme],
    Message[ExportNRGData::scale]; Throw[$Failed, invalid]];
  prefactor = If[scheme === "Y", (1+1/lambda)/2, (1-1/lambda)/Log[lambda]];
  scale[j_] := Quiet[prefactor lambda^((1-j)/2 + 1-z) band];
  If[!AllTrue[{scale[0],scale[n]}, MachineNumberQ[#] && # > 0 &],
    Message[ExportNRGData::scale]; Throw[$Failed, invalid]];
  scale[0]
];

nrgTables[seed_, input_] := Module[
  {k = Length[seed["Channels"]], rows, xi, zeta, delta, n, bad, pairing},
  rows = If[seed["Polarized"], 2 k, k];
  bad[] := (Message[ExportNRGData::tables, rows, k]; Throw[$Failed, invalid]);
  xi = input["Xi"];
  If[!SubsetQ[{"Xi","Zeta","Delta"}, Keys[input]] || !MatrixQ[xi] || Length[xi] != rows, bad[]];
  n = Length[First[xi]];
  If[!(1 <= n < 1000), bad[]];
  zeta = Lookup[input, "Zeta", ConstantArray[0, {rows,n}]];
  delta = Lookup[input, "Delta", ConstantArray[0, {k,n}]];
  If[!MatrixQ[zeta] || Dimensions[zeta] =!= {rows,n} ||
     !MatrixQ[delta] || Dimensions[delta] =!= {k,n}, bad[]];
  xi = Map[nrgReal, Normal[xi], {2}];
  zeta = Map[nrgReal, Normal[zeta], {2}];
  delta = Map[nrgValue, Normal[delta], {2}];
  If[(seed["Chain"] === "ParticleHoleSymmetric" && !AllTrue[Flatten[zeta], # == 0 &]) ||
     (seed["Chain"] =!= "Superconducting" && !AllTrue[Flatten[delta], # == 0 &]),
    Message[ExportNRGData::chain, seed["Chain"]]; Throw[$Failed, invalid]];
  (* Column j supplies xi(j-1), zeta(j), delta(j). The reader requires
     indices 0..Nmax inclusive, even for the unused end entries. Pairing
     backends also read delta and kappa when both are identically zero. *)
  pairing = MemberQ[{"SPSU2","SPU1","SPZ4","P"}, seed["SymmetryType"]];
  If[seed["Polarized"], delta = Join[delta, delta]];
  {n, Join[Append[#, 0] & /@ xi, Prepend[#, 0] & /@ zeta],
    If[pairing, Join[Prepend[#, 0] & /@ delta, ConstantArray[0, {rows,n+1}]], {}]}
];

nrgBadSeed[] := (Message[ExportNRGData::seed]; Throw[$Failed, invalid]);

(* The solver looks up every symmetry-allowed pair, including zero
   matrices. It infers the matrix dimensions from the two energy lists. *)
nrgPairs[seed_, labels_, tag_:"d"] := Module[{mod4, allowed},
  mod4 = MemberQ[{"QSZ4","SPZ4"}, seed["SymmetryType"]];
  allowed[label_, diff_] := If[tag === "d",
    Switch[label, "Q", diff == 1, "P", diff != 0, "SSZ" /; mod4, OddQ[diff], _, Abs[diff] == 1],
    If[label === "Q", diff == 0, Abs[diff] == 2 || (!mod4 && diff == 0)]];
  Select[Tuples[Range[Length[labels]], 2], And @@ MapThread[allowed,
    {seed["QuantumNumbers"], labels[[First[#]]] - labels[[Last[#]]]}] &]
];

nrgMatrices[blocks_, pairs_, sizes_, padZeros_:False] := Module[{ids, matrices, m},
  If[!MatchQ[blocks, {___Association}], nrgBadSeed[]];
  ids = Lookup[#, {"Bra","Ket"}] & /@ blocks;
  If[!DuplicateFreeQ[ids] || !SubsetQ[pairs, ids] ||
     (!padZeros && Length[ids] != Length[pairs]), nrgBadSeed[]];
  matrices = AssociationThread[ids, Lookup[blocks, "Matrix"]];
  Table[
    m = Lookup[matrices, Key[p], ConstantArray[0, sizes[[p]]]];
    If[Dimensions[m] =!= sizes[[p]], nrgBadSeed[]];
    {p, Map[nrgValue, m, {2}]}, {p, pairs}]
];

(* A named d block has no spin slot. SSZ distinguishes the two transfers;
   SS relates them by Clebsch-Gordan coefficients. Without either label
   the caller must select the physical field, including its spin. *)
nrgDoublet[seed_, op_] := Module[{level = asLevel[op], labels = seed["QuantumNumbers"]},
  If[!MemberQ[seed["Levels"], level], Return[op]];
  Which[
    MemberQ[labels, "SS"], conj[First[doublet[level]]],
    MemberQ[labels, "SSZ"], Total[conj /@ doublet[level]],
    True, $Failed]
];

(* Quantum-number differences alone do not determine tensor rank. Keep
   one fixed SU(2) component across all sectors and all named operators
   so that mixed correlators use consistent phases and normalization. *)
nrgComponentQ["s", b_] := AllTrue[b["Ranks"], zeroQ] &&
  AllTrue[Flatten[b["Matrix"] - ConjugateTranspose[b["Matrix"]]], zeroQ];
nrgComponentQ["d", b_] := AllTrue[Join[b["Ranks"], b["Component"]], # == 1/2 &];
nrgComponentQ["t", b_] := If[b["Ranks"] === {}, b["Bra"] != b["Ket"],
  b["Ranks"] === {1} && b["Component"] === {0}];

nrgObservables[seed_, labels_, sizes_, pairs_, scalars_, doublets_, triplets_] := Module[
  {type = seed["SymmetryType"], groups = {scalars,doublets,triplets}, names, allowed, make},
  If[!AllTrue[groups, AssociationQ], Message[ExportNRGData::names]; Throw[$Failed, invalid]];
  names = Join @@ (Keys /@ groups);
  If[!DuplicateFreeQ[names] || !AllTrue[names,
      StringQ[#] && StringMatchQ[#, RegularExpression["[A-Za-z][A-Za-z0-9_]*"]] &],
    Message[ExportNRGData::names]; Throw[$Failed, invalid]];
  (* In the checked version-9 solver, ISO/ISO2 and ISOSZ inherit a unit
     spin trace factor. The missing multiplicities are shell dependent
     and cannot be absorbed into the seed reduced matrix elements. *)
  If[Length[triplets] > 0 && !MemberQ[{"QS","SPSU2","QSZ","SPU1","QSZ4","SPZ4"}, type],
    Message[ExportNRGData::spin, type]; Throw[$Failed, invalid]];
  allowed["s"] = Table[{i,i}, {i, Length[sizes]}];
  allowed["d"] = pairs;
  If[Length[triplets] > 0, allowed["t"] = nrgPairs[seed, labels, "t"]];
  make[tag_, name_, input_] := Module[{op, blocks},
    op = If[tag === "d", nrgDoublet[seed, input], input];
    blocks = If[op === $Failed, $Failed, ReducedMatrixElements[seed, op]];
    If[blocks === $Failed || !AllTrue[blocks, MemberQ[allowed[tag], {#["Bra"],#["Ket"]}] &&
        nrgComponentQ[tag, #] &],
      Switch[tag, "s", Message[ExportNRGData::scalar, name],
        "d", Message[ExportNRGData::doublet, name, type], "t", Message[ExportNRGData::triplet, name]];
      Throw[$Failed, invalid]];
    {tag <> name, nrgMatrices[blocks, allowed[tag], sizes, True]}
  ];
  Join[KeyValueMap[make["s", ##] &, scalars], KeyValueMap[make["d", ##] &, doublets],
    KeyValueMap[make["t", ##] &, triplets]]
];

Options[ExportNRGData] = {"Lambda" -> 2, "z" -> 1, "Discretization" -> "Z",
  "BandRescale" -> 1, "Scalars" -> <||>, "Doublets" -> <||>, "Triplets" -> <||>};
ExportNRGData[file_String, seed_Association, input_Association, OptionsPattern[]] := Catch[Module[
  {type = seed["SymmetryType"], scheme = OptionValue["Discretization"], lambda, z, band, scale,
   k, slots, n, normal, anomalous, multiplets, labels, sizes, energies, ground, pairs,
   fields, observables, operator, table, lines},
  If[!KeyExistsQ[nrgLabels, type] || seed["QuantumNumbers"] =!= nrgLabels[type] ||
     !BooleanQ[seed["Polarized"]] || !KeyExistsQ[seed, "Chain"] ||
     !MatchQ[seed["Multiplets"], {__Association}], nrgBadSeed[]];
  k = Length[seed["Channels"]];
  slots = Switch[type, "P", 4, "U1" | "SU2", 2, _, 1];
  If[!(1 <= k <= 8) || Take[Dimensions[seed["FBlocks"]], UpTo[2]] =!= {k,slots}, nrgBadSeed[]];
  {lambda, z, band} = nrgReal /@ {OptionValue["Lambda"], OptionValue["z"], OptionValue["BandRescale"]};
  {n, normal, anomalous} = nrgTables[seed, input];
  scale = nrgScale[lambda, z, scheme, band, n];
  multiplets = seed["Multiplets"];
  labels = Lookup[multiplets, "Invar"];
  sizes = Lookup[multiplets, "Multiplicity"];
  energies = Lookup[multiplets, "Energies"];
  If[!DuplicateFreeQ[labels] || !MatrixQ[labels, IntegerQ] ||
     Length[First[labels]] != Length[nrgLabels[type]] || Length /@ energies =!= sizes ||
     !AllTrue[energies, VectorQ[#, NumericQ] && Length[#] > 0 &], nrgBadSeed[]];
  ground = Min[energies];
  pairs = nrgPairs[seed, labels];
  fields = Flatten[MapIndexed[{"f " <> nrgRow[#2-1], nrgMatrices[#1, pairs, sizes]} &,
    seed["FBlocks"], {2}], 1];
  observables = nrgObservables[seed, labels, sizes, pairs,
    OptionValue["Scalars"], OptionValue["Doublets"], OptionValue["Triplets"]];
  operator[{name_, matrices_}] := {name, ToString[Length[matrices]],
    {nrgRow[Flatten[labels[[First[#]]]]], nrgRow /@ Last[#]} & /@ matrices};
  table[rows_] := {ToString[n], nrgRow[#]} & /@ rows;
  lines = {"# Input file for NRG Ljubljana (AutoSym)", "# symtype " <> type,
    "# Lambda " <> nrgText[lambda] <> " z " <> nrgText[z] <> " discretization " <> scheme <>
      " bandrescale " <> nrgText[band] <> " polarized " <> If[seed["Polarized"], "true", "false"],
    If[FreeQ[{fields,observables,anomalous}, _Complex], {}, "# COMPLEX"],
    "#!9", nrgRow[{k,n,Length[labels]}], "# SCALE " <> nrgText[scale],
    MapThread[{nrgRow[#1], ToString[#2], nrgRow[nrgReal /@ ((#3-ground)/SetPrecision[scale,Infinity])]} &,
      {labels, sizes, energies}],
    operator /@ fields, "e", nrgText[nrgReal[ground]], operator /@ observables,
    "z", table[normal], If[anomalous === {}, {}, {"Z", table[anomalous]}]};
  Export[file, StringRiffle[Flatten[lines], "\n"] <> "\n", "Text", CharacterEncoding -> "ASCII"]
], invalid];
