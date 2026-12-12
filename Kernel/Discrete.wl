(* For a fixed axis permutation the remaining sign constraints are linear
   over GF(2). The last bit conjugates i^(degree/2) for antiunitary maps. *)
signedAction[a_, perm_, bits_] := Module[{signs, anti, g, images},
  signs = (-1)^Most[bits];
  anti = Last[bits] == 1;
  g = Flatten[({conj[#] + #, I (conj[#] - #)} & /@ a)]/Sqrt[2];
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
  <|"Modes" -> a, "Order" -> 2^Length[kernel] GroupOrder[group], "Generators" -> found|>
], invalid];

(* A faithful permutation representation on +gamma, -gamma, +i, -i. *)
DiscreteSymmetryElements::limit = "Group order `1` exceeds \"MaxOrder\" -> `2`.";
Options[DiscreteSymmetryElements] = {"MaxOrder" -> 4096};
DiscreteSymmetryElements[group_Association, OptionsPattern[]] := Module[
  {a = group["Modes"], n, encode, decode, elements},
  If[group["Order"] > OptionValue["MaxOrder"],
    Message[DiscreteSymmetryElements::limit, group["Order"], OptionValue["MaxOrder"]];
    Return[$Failed]];
  n = 2 Length[a];
  encode[op_] := With[{p = op["Permutation"], s = op["Signs"]},
    PermutationCycles[Join[p + n (1-s)/2, p + n (1+s)/2,
      2 n + If[op["Antiunitary"], {2,1}, {1,2}]]]];
  decode[cycle_] := With[{p = PermutationList[cycle, 2 n+2]},
    signedAction[a, Mod[Take[p, n], n, 1],
      Append[Boole[# > n] & /@ Take[p, n], Boole[Last[p] == 2 n+1]]]];
  elements = GroupElements[PermutationGroup[encode /@ group["Generators"]]];
  decode /@ elements
];
