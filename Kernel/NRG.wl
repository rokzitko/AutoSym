NRGSymmetry::input = "Supply spin-1/2 fermion levels and one distinct terminal level per channel (1 to 8 channels).";
NRGSymmetry::chain = "Use \"Normal\", \"ParticleHoleSymmetric\" or \"Superconducting\" for \"Chain\" and a Boolean for \"Polarized\".";
NRGSymmetry::type = "Symmetry type `1` is unavailable for this seed and chain. Compatible types: `2`.";
NRGSeed::input = "Supply a purely fermionic NRGSymmetry result with at most `1` modes.";

(* Quantum-number order in NRG Ljubljana's initInvar(). ISO2 shifts the
   second channel by one site; SU2 denotes isospin, SPSU2 denotes spin. *)
nrgLabels = <|"ISO" -> {"II","SS"}, "ISO2" -> {"II","SS"}, "ISOSZ" -> {"II","SSZ"},
  "SU2" -> {"II"}, "QS" -> {"Q","SS"}, "QSZ" -> {"Q","SSZ"}, "QSZ4" -> {"Q","SSZ"},
  "U1" -> {"Q"}, "SPSU2" -> {"SS"}, "SPU1" -> {"SSZ"}, "SPZ4" -> {"SSZ"}, "P" -> {"P"}|>;

doublet[a_[i___]] := {a[AN,i,UP], a[AN,i,DO]};

(* With Q conserved, the real amplitudes v of conserved Sum[v_i Ix_i]
   are closed under entrywise triple products: commute successively with
   Q, Ix(w) and Ix(u). Thus in reduced row echelon form v^3 = v and
   v^2 w = 0 for distinct rows (check their pivot coordinates). The
   disjoint signed supports can be oriented independently, without a
   search over 2^L assignments. A missing site precludes total isospin. *)
isospinSupports[terms_, data_] := Module[{column, m, rows},
  column[level_] := With[{x = majoranaTerms[isospinx[level], data]},
    Lookup[x, Key[#], 0] & /@ data["Planes"]];
  m = constraintMatrix[terms, data] . SparseArray[Transpose[column /@ data["Levels"]]];
  rows = exactKernel[m];
  If[rows === {}, Return[{}]];
  rows = Simplify[RowReduce[rows]];
  If[!AllTrue[Flatten[rows], MemberQ[{-1,0,1}, #] &] ||
     Max[Total[Abs[rows]]] > 1 || !validKernelQ[m, rows],
    Message[FindSymmetries::kernel]; Throw[$Failed, invalid]];
  If[Min[Total[Abs[rows]]] == 0, {}, rows]
];

orientIsospin[{}, _, _] := {};
orientIsospin[rows_, ends_, target_] := Module[{signs},
  signs = FirstCase[#[[ends]] target, Except[0], 1] & /@ rows;
  signs = signs . rows;
  If[signs[[ends]] === target, signs, {}]
];

(* exp(i Pi Sz) on fields and Cartesian local moments. Its square is
   fermion parity up to a fixed sign from the local spins. *)
spinRotationQ[h_, data_, phase_:1] := Module[{a = data["Modes"], s = data["Moments"], phases, rules},
  phases = Flatten[ConstantArray[{-I,I}, Length[data["Levels"]]]];
  rules = Thread[Join[a, conj /@ a, Flatten[s]] ->
    Join[phases a, -phases (conj /@ a), Flatten[{-1,-1,1} # & /@ s]]];
  zeroQ[Expand[(h /. rules) - phase h]]
];

Options[NRGSymmetry] = {"Chain" -> "Normal", "Polarized" -> False,
  "Spins" -> {}, "SymmetryType" -> Automatic};
NRGSymmetry[h_, specs_List, channels_List, OptionsPattern[]] := Catch[Module[
  {chain = OptionValue["Chain"], polarized = OptionValue["Polarized"], type = OptionValue["SymmetryType"],
   data, levels, ends, positions, terms, q, sz, sp, charge, axial, spin, z4, seed,
   supports, iso = {}, iso2 = {}, types, labels, signs, axes, raises, centers},
  If[!StringQ[chain] || !MemberQ[{"Normal","ParticleHoleSymmetric","Superconducting"}, chain] ||
     !BooleanQ[polarized],
    Message[NRGSymmetry::chain]; Return[$Failed]];
  data = modeData[specs, OptionValue["Spins"]];
  levels = data["Levels"];
  ends = asLevel /@ channels;
  If[!(1 <= Length[ends] <= 8) || !DuplicateFreeQ[ends] || !SubsetQ[levels, ends] ||
     data["Modes"] =!= Flatten[doublet /@ levels],
    Message[NRGSymmetry::input]; Return[$Failed]];
  terms = majoranaTerms[h, data];
  q = Total[number /@ levels] - Length[levels];
  sz = Total[spinz /@ levels] + Total[Last /@ data["Moments"]];
  sp = Total[spinplus /@ levels] + Total[(#[[1]] + I #[[2]] &) /@ data["Moments"]];
  charge = ConservedQ[h, q];
  axial = ConservedQ[h, sz];
  spin = axial && ConservedQ[h, sp];
  z4 = axial || spinRotationQ[h, data];
  seed = <|"Charge" -> charge, "SpinSU2" -> spin, "SpinZ" -> axial, "SpinZ4" -> z4|>;
  (* The tail may remove a seed symmetry. Never promote a hidden or
     rotated SU(2) merely because the abstract Lie algebra matches. *)
  charge = charge && chain =!= "Superconducting";
  spin = spin && !polarized;
  If[charge && chain === "ParticleHoleSymmetric" && !polarized,
    supports = isospinSupports[terms, data];
    positions = First[FirstPosition[levels, #, Missing[], {1}]] & /@ ends;
    iso = orientIsospin[supports, positions, ConstantArray[1, Length[ends]]];
    If[Length[ends] == 2, iso2 = orientIsospin[supports, positions, {1,-1}]]];
  types = Keys[Select[<|
    "ISO" -> (iso =!= {} && spin), "ISO2" -> (iso2 =!= {} && spin),
    "ISOSZ" -> (iso =!= {} && axial), "SU2" -> (iso =!= {}),
    "QS" -> (charge && spin), "QSZ" -> (charge && axial),
    "QSZ4" -> (charge && z4), "U1" -> charge, "SPSU2" -> spin,
    "SPU1" -> axial, "SPZ4" -> z4, "P" -> True|>, TrueQ]];
  If[type === Automatic, type = First[types]];
  If[!StringQ[type] || !MemberQ[types, type], Message[NRGSymmetry::type, type, types]; Return[$Failed]];
  labels = nrgLabels[type];
  signs = If[MemberQ[labels, "II"], If[type === "ISO2", iso2, iso], {}];
  axes = raises = centers = {};
  If[signs =!= {}, axes = {q/2}; raises = {signs . (isospinplus /@ levels)}];
  If[MemberQ[labels, "SS"], AppendTo[axes, sz]; AppendTo[raises, sp]];
  If[MemberQ[labels, "Q"], AppendTo[centers, q]];
  If[MemberQ[labels, "SSZ"] && !MemberQ[{"QSZ4","SPZ4"}, type], AppendTo[centers, sz]];
  Join[KeyTake[data, {"Levels","Modes","Spins"}], <|"Hamiltonian" -> h,
    "Channels" -> ends, "Chain" -> chain, "Polarized" -> polarized, "SeedSymmetries" -> seed,
    "CompatibleTypes" -> types, "SymmetryType" -> type, "QuantumNumbers" -> labels,
    "IsospinSigns" -> signs, "Jz" -> axes, "JPlus" -> raises, "Center" -> centers|>]
], invalid];

(* For a highest-weight ket, 2 Iz + 1 and 2 Sz + 1 are precisely II and
   SS. Use the actual physical raising operators even if the cluster has
   a larger algebra, or the Cartan basis found by AutoSym is rotated. *)
nrgHighest[match_, states_] := Module[
  {labels = match["QuantumNumbers"], mod4, raises, key, groups, nonabelian,
   ids, mults, v, identity = IdentityMatrix[Length[states]]},
  mod4 = MemberQ[{"QSZ4","SPZ4"}, match["SymmetryType"]];
  raises = matrixrepresentationvcsparse[#, states] & /@ match["JPlus"];
  key[ket_] := Module[{occ = List @@ ket, q, ssz},
    q = Total[occ] - Length[match["Levels"]];
    ssz = 1 + Total[Subtract @@@ Partition[occ, 2]];
    (* nrginit/basis.m measures P from half filling. Keep (-1)^N
       separately in "Parity" for the actual fermionic grading. *)
    labels /. {"Q" -> q, "II" -> q+1, "SS" -> ssz,
      "SSZ" -> If[mod4, Mod[ssz, 4], ssz], "P" -> -(-1)^q}
  ];
  groups = GroupBy[Range[Length[states]], key[states[[#]]] &];
  nonabelian = Flatten[Position[labels, "II" | "SS", {1}]];
  Flatten[Last[Reap[Do[
    mults = label[[nonabelian]];
    If[Min[mults] < 1, Continue[]];
    ids = groups[label];
    v = identity[[ids]];
    If[raises =!= {},
      v = Normal[NullSpace[Join @@ (#[[All, ids]] & /@ raises)]];
      If[v === {}, Continue[]];
      v = Orthogonalize[v] . identity[[ids]]];
    Sow[<|"Invar" -> label, "Parity" -> (-1)^Total[List @@ states[[First[ids]]]],
      "DynkinLabels" -> mults-1, "Dimension" -> Times @@ mults,
      "Multiplicity" -> Length[v], "Vectors" -> v|>],
    {label, Sort[Keys[groups]]}]]], 1]
];

(* nrginit/initial.m, makeireducf: U1 and SU2 store up then down,
   whereas P stores down then up for each of creation and annihilation.
   With SSZ the two creation blocks have disjoint bra-ket pairs. For SS
   the highest component suffices, including for a Nambu tensor. *)
boundaryBlocks[basis_, end_] := Module[{up, down, reduce},
  {up, down} = conj /@ doublet[end];
  reduce[op_] := ReducedMatrixElements[basis, op];
  Which[
    basis["SymmetryType"] === "P", reduce /@ {down, up, conj[down], conj[up]},
    MemberQ[basis["QuantumNumbers"], "SS"], {reduce[up]},
    MemberQ[basis["QuantumNumbers"], "SSZ"], {Join[reduce[up], reduce[down]]},
    True, reduce /@ {up, down}]
];

Options[NRGSeed] = Options[SymmetryAdaptedBasis];
NRGSeed[match_Association, OptionsPattern[]] := Catch[Block[{BASIS}, Module[
  {limit = OptionValue["MaxModes"], levels, states, highest, basis},
  If[!KeyExistsQ[match, "SymmetryType"] || match["Spins"] =!= {} ||
     !TrueQ[Length[match["Modes"]] <= limit],
    Message[NRGSeed::input, limit]; Return[$Failed]];
  levels = match["Levels"];
  states = nonebasisvc[levels][[1,2]];
  highest = nrgHighest[match, states];
  basis = Join[KeyTake[match, {"SymmetryType","QuantumNumbers","Channels","Chain","Polarized","IsospinSigns"}],
    assembleMultiplets[levels, states, highest, match["Jz"], match["JPlus"],
      match["Center"], match["Hamiltonian"]]];
  Append[basis, "FBlocks" -> (boundaryBlocks[basis, #] & /@ match["Channels"])]
]], invalid];
