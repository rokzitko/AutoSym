FindConservedOperators::degree = "Expected a nonnegative integer degree or All and parity 1, -1 or All; got `1` and `2`.";
FindConservedOperators::limit = "The search requires `1` Majorana words, exceeding \"MaxWords\" -> `2`.";
CommutantDimensions::input = "Provide a purely fermionic Hamiltonian with exact algebraic matrix elements and at most `1` modes.";

(* B_A = i^Floor[|A|/2] product_{a in A} gamma_a, in ascending order.
   For overlap k, B_A B_B = (-1)^inversions 2^-k i^p B_{A xor B},
   where p = k - (|A| mod 2)(|B| mod 2). Only odd p contributes to
   -i[B_A,B_B]. Keep ALL output degrees, including those above the cutoff. *)
wordMask[w_] := Total[2^(w-1)];
wordMatrix[terms_, words_] := Module[
  {masks = wordMask /@ words, odd = Mod[Length /@ words, 2], rows = <||>, row, add, entries},
  row[key_] := If[KeyExistsQ[rows, key], rows[key], rows[key] = Length[rows]+1];
  add[w_, value_] := Module[{mask, prefix, overlap, phase, sign},
    mask = wordMask[w];
    (* Each b < a contributes one inversion when passing B through A. *)
    prefix = BitXor @@ (2^(w-1)-1);
    overlap = DigitCount[BitAnd[mask, masks], 2, 1];
    phase = If[OddQ[Length[w]], overlap - odd, overlap];
    sign = (-1)^DigitCount[BitAnd[prefix, masks], 2, 1];
    Do[Sow[{row[BitXor[mask, masks[[i]]]], i} ->
        value sign[[i]] 2^(1-overlap[[i]]) (-1)^Floor[phase[[i]]/2]],
      {i, Flatten[Position[phase, _?OddQ, {1}]]}]
  ];
  entries = Flatten[Last[Reap[KeyValueMap[add, terms]]], 1];
  SparseArray[entries, {Max[1, Length[rows]], Length[words]}]
];

wordOperators[vectors_, words_, modes_] := Module[{g = majoranaFields[modes], factor, op, make},
  (* Collapse i gamma_(2j-1) gamma_(2j) before expanding in Dirac fields. *)
  factor[{a_}] := g[[a]];
  factor[{a_, b_}] := With[{c = modes[[b/2]]}, nc[conj[c], c] - 1/2];
  op[i_] := op[i] = With[{factors = SplitBy[words[[i]], Ceiling[#/2] &]},
    Expand[I^Quotient[Count[factors, {_}], 2] Apply[nc, factor /@ factors]]];
  make[v_] := With[{indices = Flatten[SparseArray[v]["NonzeroPositions"]]},
    Expand[Total[(v[[#]] op[#] &) /@ indices]]];
  make /@ vectors
];

wordKernel[m_] := Module[{v = exactKernel[m]},
  If[!validKernelQ[m, v], Message[FindSymmetries::kernel]; Throw[$Failed, invalid]];
  v
];

(* Intersect a real space of Hermitian operators with the ordinary
   commutant of a list of Hermitian generators. *)
wordCentralizer[space_, generators_, words_] := Module[
  {basis = SparseArray[space], active, ids, terms, m, v},
  active = Union[Last /@ basis["NonzeroPositions"]];
  Do[
    ids = Flatten[SparseArray[g]["NonzeroPositions"]];
    terms = AssociationThread[words[[ids]] -> g[[ids]]];
    m = wordMatrix[terms, words[[active]]] . Transpose[basis[[All, active]]];
    If[m["NonzeroValues"] === {}, Continue[]];
    v = wordKernel[m];
    If[v === {}, basis = {}; Break[]];
    basis = SparseArray[v] . basis,
    {g, generators}];
  Normal[basis]
];

(* At degree d, z is the commutant of H and all lower-degree solutions,
   modulo the identity. By the finite-dimensional double commutant theorem
   z' is exactly their unital *-algebra, including arbitrary powers of H.
   The rightmost pivots give coordinates within the current degree. *)
remainderIndices[words_, vectors_, pivots_, degrees_, cutoff_] := Module[
  {z = vectors, groups, products, redundant, new, keep = {}},
  groups = SplitBy[Range[Count[degrees, d_ /; d <= cutoff]], degrees[[#]] &];
  Do[
    products = wordCentralizer[vectors[[ids]], z, words];
    redundant = If[products === {}, {}, pivotColumns[products[[All, pivots[[ids]]]]]];
    new = ids[[Complement[Range[Length[ids]], redundant]]];
    keep = Join[keep, new];
    If[new =!= {} && ids =!= Last[groups],
      z = wordCentralizer[z, vectors[[new]], words];
      If[z === {}, Break[]]],
    {ids, groups}];
  keep
];

Options[FindConservedOperators] = {"Parity" -> 1, "MaxWords" -> 1024, "ReduceProducts" -> False};
FindConservedOperators[h_, levels_List, opts:OptionsPattern[]] :=
  FindConservedOperators[h, levels, 4, opts];
FindConservedOperators[h_, levels_List, degree:Except[_Rule | _RuleDelayed], OptionsPattern[]] :=
 Catch[Module[
  {data, n, parity = OptionValue["Parity"], limit = OptionValue["MaxWords"], orders, reduce, count,
   terms, words, matrix, vectors, pivots, degrees, ops, result, keep, rows, cols},
  If[!(degree === All || (IntegerQ[degree] && degree >= 0)) || !MemberQ[{1,-1,All}, parity],
    Message[FindConservedOperators::degree, degree, parity]; Return[$Failed]];
  data = modeData[levels, {}];
  n = 2 Length[data["Modes"]];
  orders = Select[Range[If[degree === All, n, Min[degree, n]]], parity === All || (-1)^# == parity &];
  reduce = TrueQ[OptionValue["ReduceProducts"]] && orders =!= {};
  count = If[reduce, 2^n-1, Total[Binomial[n, orders]]];
  If[!TrueQ[count <= limit], Message[FindConservedOperators::limit, count, limit]; Return[$Failed]];
  terms = majoranaTerms[h, data];
  words = Flatten[Subsets[Range[n], {#}] & /@ If[reduce, Range[n], orders], 1];
  vectors = pivots = degrees = keep = {};
  If[count > 0,
    matrix = wordMatrix[terms, words];
    vectors = wordKernel[matrix];
    If[vectors =!= {},
      (* Pivot from highest degree down: rows of degree <= k then span
         the entire kernel through k, including mixed-degree solutions. *)
      vectors = Reverse[RowReduce[Reverse /@ vectors], {1,2}];
      pivots = (count + 1 - First[FirstPosition[Reverse[#], 1]] &) /@ vectors;
      degrees = Length /@ words[[pivots]]]];
  If[reduce,
    keep = remainderIndices[words, vectors, pivots, degrees, Last[orders]];
    rows = Select[Range[Length[degrees]], MemberQ[orders, degrees[[#]]] &];
    cols = Select[Range[count], MemberQ[orders, Length[words[[#]]]] &];
    keep = Pick[Range[Length[rows]], MemberQ[keep, #] & /@ rows];
    words = words[[cols]];
    degrees = degrees[[rows]];
    vectors = If[rows === {}, {}, vectors[[rows, cols]]]];
  ops = wordOperators[vectors, words, data["Modes"]];
  result = Join[KeyTake[data, {"Levels", "Modes"}],
    <|"Words" -> words, "Coefficients" -> vectors, "Operators" -> ops,
      "Dimension" -> Length[vectors], "Degrees" -> degrees, "Parities" -> (-1)^degrees|>];
  If[TrueQ[OptionValue["ReduceProducts"]],
    AssociateTo[result, <|"RemainderIndices" -> keep, "Remainder" -> ops[[keep]]|>]];
  result
 ], invalid];

(* A square-free factor of degree k with multiplicity m represents k
   distinct energies and k m^2 commuting Hermitian matrix elements.
   Apply this also to the product of the parity polynomials: the cross
   term 2 m_even m_odd counts the odd operators at each shared energy. *)
spectralCounts[p_, e_] := Module[{factors, degrees},
  factors = FactorSquareFreeList[p, Extension -> Automatic];
  degrees = Exponent[First[#], e] & /@ factors;
  {Total[degrees], degrees . (Last /@ factors)^2}
];

(* Simplify hopping phases before taking determinants or eigenvectors. *)
algebraicFockMatrix[h_, states_] := Module[{m = matrixrepresentationvcsparse[h, states]},
  If[!AllTrue[DeleteDuplicates[m["NonzeroValues"]], NumericQ[#] && TrueQ[Element[#, Algebraics]] &],
    Return[$Failed]];
  Map[RootReduce[ExpToTrig[#]] &, m, {2}]
];

Options[CommutantDimensions] = {"MaxModes" -> 8};
CommutantDimensions[h_, levels_List, OptionsPattern[]] := Catch[Block[{BASIS}, Module[
  {data = modeData[levels, {}], limit = OptionValue["MaxModes"], n, states, sectors,
   e, characteristic, polynomials, distinct, total, even},
  n = Length[data["Modes"]];
  If[!TrueQ[n <= limit], Message[CommutantDimensions::input, limit]; Return[$Failed]];
  majoranaTerms[h, data];
  states = If[n == 0, {vc[]}, nonebasisvc[data["Levels"]][[1,2]]];
  sectors = GatherBy[states, EvenQ[Total[List @@ #]] &];
  characteristic[block_] := Module[{m = algebraicFockMatrix[h, block]},
    If[m === $Failed, Message[CommutantDimensions::input, limit]; Throw[$Failed, invalid]];
    Collect[CharacteristicPolynomial[Normal[m], e], e, RootReduce]
  ];
  polynomials = PadRight[characteristic /@ sectors, 2, 1];
  {distinct, total} = spectralCounts[Times @@ polynomials, e];
  even = Total[Last[spectralCounts[#, e]] & /@ polynomials];
  <|"Dimension" -> total-1, "EvenDimension" -> even-1, "OddDimension" -> total-even,
    "DistinctEnergies" -> distinct, "ParityPaired" -> zeroQ[Subtract @@ polynomials]|>
]], invalid];
