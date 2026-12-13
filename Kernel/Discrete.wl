(* For a fixed axis permutation the remaining sign constraints are linear
   over GF(2). The last bit conjugates i^(degree/2) for antiunitary maps. *)
signedAction[a_, perm_, bits_] := Module[{signs, anti, g, images},
  signs = (-1)^Most[bits];
  anti = Last[bits] == 1;
  g = majoranaFields[a];
  images = Expand[(#[[1]] + If[anti, -I, I] #[[2]])/Sqrt[2]] & /@
    Partition[signs g[[perm]], 2];
  (* (-1)^N is (-2 i)^M times the ordered product of all 2M axes. *)
  <|"Permutation" -> perm, "Signs" -> signs, "Antiunitary" -> anti,
    "ParitySign" -> Signature[perm] (Times @@ signs) If[anti, (-1)^Length[a], 1],
    "Rules" -> Thread[Join[a, conj /@ a] -> Join[images, conj /@ images]]|>
];

(* Complex conjugation here acts on coefficients, not on operator order. *)
conjugateScalars[expr_Plus] := conjugateScalars /@ expr;
conjugateScalars[expr_Times] := conjugateScalars /@ expr;
conjugateScalars[x_] := If[TrueQ[isnumericQ[x]], Conjugate[x], x];
SymmetryAction[op_, action_Association] := Expand[
  If[TrueQ[action["Antiunitary"]], conjugateScalars[Expand[op]], op] /. action["Rules"]];

FindDiscreteSymmetries::limit = "Search exceeded `1` permutation nodes. Increase \"MaxNodes\" for this model.";
Options[FindDiscreteSymmetries] = {"MaxNodes" -> 100000};
FindDiscreteSymmetries[h_, levels_List, OptionsPattern[]] := Catch[Module[
  {data, a, terms, words, n, inc, eq, red, rank, piv, kernel, overlap,
   lift, visit, found, group, cycles, nodes = 0, limit = OptionValue["MaxNodes"]},
  data = modeData[levels, {}];
  a = data["Modes"];
  n = 2 Length[a];
  terms = majoranaTerms[h, data];
  words = Keys[terms];
  inc = Table[Boole[MemberQ[w, i]], {w, words}, {i, n}];
  overlap = If[words === {}, ConstantArray[0, {n,n}], Transpose[inc] . inc];
  eq = MapThread[Append, {inc, Mod[(Length /@ words)/2, 2]}];
  If[words === {},
    kernel = IdentityMatrix[n+1],
    kernel = NullSpace[eq, Modulus -> 2];
    rank = n + 1 - Length[kernel];
    red = RowReduce[Join[eq, IdentityMatrix[Length[eq]], 2], Modulus -> 2];
    piv = First[FirstPosition[#, 1]] & /@ Take[red, rank]];
  found = signedAction[a, Range[n], #] & /@ kernel;
  cycles = {Cycles[{}]};
  group = PermutationGroup[cycles];
  lift[p_] := Module[{image, target, rhs, bit, bits, cycle},
    cycle = PermutationCycles[p];
    If[GroupElementQ[group, cycle], Return[]];
    bits = ConstantArray[0, n+1];
    If[words =!= {},
      rhs = Table[
        image = p[[w]];
        target = terms[Sort[image]];
        bit = Signature[image] terms[w];
        Which[MissingQ[target], -1, zeroQ[bit-target], 0, zeroQ[bit+target], 1, True, -1],
        {w, words}];
      If[MemberQ[rhs, -1], Return[]];
      rhs = Mod[red[[All, n+2 ;;]] . rhs, 2];
      If[MemberQ[Drop[rhs, rank], 1], Return[]];
      bits[[piv]] = Take[rhs, rank]];
    AppendTo[found, signedAction[a, p, bits]];
    AppendTo[cycles, cycle];
    group = PermutationGroup[cycles]
  ];
  (* Preserve each Dirac pair as a set. Matching incidence counts on the
     assigned axes prunes permutations before the signed lift is attempted. *)
  visit[p_, left_] := Module[{next, k = Length[p]+2},
    If[++nodes > limit, Message[FindDiscreteSymmetries::limit, limit]; Throw[$Failed, invalid]];
    If[left === {}, lift[p]; Return[]];
    Do[
      next = Join[p, pair];
      If[overlap[[next, next]] === overlap[[1 ;; k, 1 ;; k]],
        visit[next, Delete[left, i]]],
      {i, Length[left]}, {pair, {left[[i]], Reverse[left[[i]]]}}]
  ];
  visit[{}, Partition[Range[n], 2]];
  <|"Levels" -> data["Levels"], "Modes" -> a, "Order" -> 2^Length[kernel] GroupOrder[group], "Generators" -> found|>
], invalid];

(* A faithful permutation representation on +gamma, -gamma, +i, -i. *)
actionPermutation[op_] := With[{p = op["Permutation"], s = op["Signs"], n = Length[op["Signs"]]},
  PermutationCycles[Join[p + n (1-s)/2, p + n (1+s)/2,
    2 n + If[op["Antiunitary"], {2,1}, {1,2}]]]
];

DiscreteSymmetryElements::limit = "Group order `1` exceeds \"MaxOrder\" -> `2`.";
Options[DiscreteSymmetryElements] = {"MaxOrder" -> 4096};
DiscreteSymmetryElements[group_Association, OptionsPattern[]] := Module[
  {a = group["Modes"], n, decode, elements},
  If[group["Order"] > OptionValue["MaxOrder"],
    Message[DiscreteSymmetryElements::limit, group["Order"], OptionValue["MaxOrder"]];
    Return[$Failed]];
  n = 2 Length[a];
  decode[cycle_] := With[{p = PermutationList[cycle, 2 n+2]},
    signedAction[a, Mod[Take[p, n], n, 1],
      Append[Boole[# > n] & /@ Take[p, n], Boole[Last[p] == 2 n+1]]]];
  elements = GroupElements[PermutationGroup[actionPermutation /@ group["Generators"]]];
  decode /@ elements
];

ManyBodySymmetry::input = "Supply a discrete group with at most `1` modes and one of its transformations in the same mode order.";
SymmetryProduct::input = "Supply two many-body symmetries in the same Fock basis.";
DiscreteSymmetryBasis::input = "Supply commuting parity-preserving unitary many-body symmetries in the same Fock basis.";

(* A particle-hole exchange fills the corresponding output mode in the
   transformed vacuum. Fix its coefficient to +1. Acting with the mapped
   creators from right to left includes both permutation and hole signs. *)
liftMatrix[op_, states_] := Module[{images, vac, ket, index, entry},
  images = BASIS /. op["Rules"];
  vac = vc @@ (Boole[!FreeQ[images, conj[#]]] & /@ BASIS);
  ket[{}] = vac;
  ket[ids_] := ket[ids] = ap[images[[First[ids]]], ket[Rest[ids]]];
  index = AssociationThread[states -> Range[Length[states]]];
  entry[v_vc, j_] := {index[v], j} -> 1;
  entry[z_ v_vc, j_] := {index[v], j} -> z;
  SparseArray[Table[entry[ket[Flatten[Position[List @@ states[[j]], 1]]], j],
    {j, Length[states]}], {Length[states], Length[states]}]
];

(* For a monomial unitary a constant nonzero diagonal on a sector
   already implies scalar action there. *)
scalarByParity[mat_, states_] := Map[Function[values,
    If[First[values] =!= 0 && SameQ @@ values, First[values], Missing["NotScalar"]]],
  GroupBy[Range[Length[states]], (-1)^Total[List @@ states[[#]]] & -> (mat[[#,#]] &)]];

composeMatrix[a_, b_] := a["Matrix"] . If[a["Antiunitary"], Conjugate[b["Matrix"]], b["Matrix"]];

fockAction[basis_, op_, mat_] := Module[{lift, square, phases, kramers},
  lift = Join[KeyTake[basis, {"Levels", "Modes", "FockStates"}], op,
    <|"Matrix" -> mat, "Phase" -> First[mat[[All,1]]["NonzeroValues"]]|>];
  square = composeMatrix[lift, lift];
  phases = scalarByParity[square, lift["FockStates"]];
  kramers = If[op["Antiunitary"] && op["ParitySign"] == 1, Keys[Select[phases, # === -1 &]], {}];
  Join[lift, <|"Square" -> square, "SquareByParity" -> phases, "KramersParities" -> kramers|>]
];

Options[ManyBodySymmetry] = {"MaxModes" -> 8};
ManyBodySymmetry[group_Association, action_Association, OptionsPattern[]] := Block[{BASIS}, Module[
  {a = group["Modes"], p = action["Permutation"], s = action["Signs"], anti = action["Antiunitary"],
   limit = OptionValue["MaxModes"], op, states},
  If[!IntegerQ[group["Order"]] || !ListQ[group["Levels"]] || !ListQ[a] || !TrueQ[Length[a] <= limit] ||
     !ListQ[p] || Sort[p] =!= Range[2 Length[a]] || !ListQ[s] || Length[s] != Length[p] ||
     !AllTrue[s, MemberQ[{-1,1}, #] &] || !BooleanQ[anti],
    Message[ManyBodySymmetry::input, limit]; Return[$Failed]];
  op = signedAction[a, p, Append[(1-s)/2, Boole[anti]]];
  If[op["Rules"] =!= action["Rules"] || op["ParitySign"] =!= action["ParitySign"] ||
     !TrueQ[GroupElementQ[PermutationGroup[actionPermutation /@ group["Generators"]], actionPermutation[op]]],
    Message[ManyBodySymmetry::input, limit]; Return[$Failed]];
  states = nonebasisvc[group["Levels"]][[1,2]];
  If[conj /@ BASIS =!= a, Message[ManyBodySymmetry::input, limit]; Return[$Failed]];
  fockAction[Append[group, "FockStates" -> states], op, liftMatrix[op, states]]
]];

sameFockQ[a_, b_] := AssociationQ[a] && AssociationQ[b] && KeyExistsQ[a, "Matrix"] &&
  KeyExistsQ[b, "Matrix"] && ListQ[a["Modes"]] && a["Modes"] === b["Modes"] &&
  a["FockStates"] === b["FockStates"];

SymmetryProduct[a_Association, b_Association] := Module[{p, op, ab, ba},
  If[!sameFockQ[a, b], Message[SymmetryProduct::input]; Return[$Failed]];
  p = b["Permutation"];
  op = signedAction[a["Modes"], a["Permutation"][[p]],
    Append[(1-b["Signs"] a["Signs"][[p]])/2, Boole[Xor[a["Antiunitary"], b["Antiunitary"]]]]];
  ab = composeMatrix[a, b];
  ba = composeMatrix[b, a];
  Append[fockAction[a, op, ab], "CommutationByParity" ->
    scalarByParity[ConjugateTranspose[ba] . ab, a["FockStates"]]]
];

DiscreteSymmetryBasis[lift_Association] := DiscreteSymmetryBasis[{lift}];
DiscreteSymmetryBasis[lifts_List] := Catch[Module[{blocks, mat},
  If[lifts === {} || !AllTrue[lifts, sameFockQ[First[lifts], #] &&
       #["Antiunitary"] === False && #["ParitySign"] === 1 &] ||
     !AllTrue[Subsets[Lookup[lifts, "Matrix"], {2}], Function[pair,
       AllTrue[(Dot @@ pair - Dot @@ Reverse[pair])["NonzeroValues"], # === 0 &]]],
    Message[DiscreteSymmetryBasis::input]; Return[$Failed]];
  blocks = parityBlocks[First[lifts]["FockStates"]];
  Do[mat = lift["Matrix"];
    blocks = Flatten[splitWeight[#, mat] & /@ blocks, 1], {lift, lifts}];
  Join[KeyTake[First[lifts], {"Levels", "FockStates"}], <|"Blocks" -> blocks|>]
], invalid];
