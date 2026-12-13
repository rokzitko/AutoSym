ExportNRGData::seed = "Expected an NRGSeed with consistent sector labels, energies and boundary matrices.";
ExportNRGData::tables = "Supply \"Xi\" and optional \"Zeta\" and \"Delta\" matrices with 1 to 999 columns, one per added site. Expected `1` rows for Xi and Zeta and `2` for Delta.";
ExportNRGData::chain = "The Wilson coefficients violate the `1` chain assumption of the seed.";
ExportNRGData::scale = "Use Lambda > 1, 0 < z <= 1, positive BandRescale and Discretization \"Y\", \"C\" or \"Z\".";
ExportNRGData::real = "Expected a finite real number representable in double precision, got `1`.";
ExportNRGData::scalar = "Supply an association of named, Hermitian symmetry scalars. Check the operator and its name: `1`.";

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
nrgPairs[seed_, labels_] := Module[{mod4, allowed},
  mod4 = MemberQ[{"QSZ4","SPZ4"}, seed["SymmetryType"]];
  allowed[label_, diff_] := Switch[label,
    "Q", diff == 1, "P", diff != 0, "SSZ" /; mod4, OddQ[diff], _, Abs[diff] == 1];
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

nrgScalars[seed_, scalars_, sizes_] := Module[{bad, pairs, blocks},
  bad[name_] := (Message[ExportNRGData::scalar, name]; Throw[$Failed, invalid]);
  If[!AssociationQ[scalars], bad[scalars]];
  pairs = Table[{i,i}, {i, Length[sizes]}];
  Table[
    If[!StringQ[name] || !StringMatchQ[name, RegularExpression["[A-Za-z][A-Za-z0-9_]*"]], bad[name]];
    blocks = ReducedMatrixElements[seed, scalars[name]];
    If[blocks === $Failed || !AllTrue[blocks, #["Bra"] == #["Ket"] &&
       AllTrue[#["Ranks"], zeroQ] && AllTrue[Flatten[#["Matrix"] - ConjugateTranspose[#["Matrix"]]], zeroQ] &],
      bad[name]];
    {"s" <> name, nrgMatrices[blocks, pairs, sizes, True]}, {name, Keys[scalars]}]
];

Options[ExportNRGData] = {"Lambda" -> 2, "z" -> 1, "Discretization" -> "Z",
  "BandRescale" -> 1, "Scalars" -> <||>};
ExportNRGData[file_String, seed_Association, input_Association, OptionsPattern[]] := Catch[Module[
  {type = seed["SymmetryType"], scheme = OptionValue["Discretization"], lambda, z, band, scale,
   k, slots, n, normal, anomalous, multiplets, labels, sizes, energies, ground, pairs,
   fields, scalars, operator, table, lines},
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
  scalars = nrgScalars[seed, OptionValue["Scalars"], sizes];
  operator[{name_, matrices_}] := {name, ToString[Length[matrices]],
    {nrgRow[Flatten[labels[[First[#]]]]], nrgRow /@ Last[#]} & /@ matrices};
  table[rows_] := {ToString[n], nrgRow[#]} & /@ rows;
  lines = {"# Input file for NRG Ljubljana (AutoSym)", "# symtype " <> type,
    "# Lambda " <> nrgText[lambda] <> " z " <> nrgText[z] <> " discretization " <> scheme <>
      " bandrescale " <> nrgText[band] <> " polarized " <> If[seed["Polarized"], "true", "false"],
    If[FreeQ[{fields,scalars,anomalous}, _Complex], {}, "# COMPLEX"],
    "#!9", nrgRow[{k,n,Length[labels]}], "# SCALE " <> nrgText[scale],
    MapThread[{nrgRow[#1], ToString[#2], nrgRow[nrgReal /@ ((#3-ground)/SetPrecision[scale,Infinity])]} &,
      {labels, sizes, energies}],
    operator /@ fields, "e", nrgText[nrgReal[ground]], operator /@ scalars,
    "z", table[normal], If[anomalous === {}, {}, {"Z", table[anomalous]}]};
  Export[file, StringRiffle[Flatten[lines], "\n"] <> "\n", "Text", CharacterEncoding -> "ASCII"]
], invalid];
