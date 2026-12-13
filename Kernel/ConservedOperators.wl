FindConservedOperators::degree = "Expected a nonnegative integer degree or All and parity 1, -1 or All; got `1` and `2`.";
FindConservedOperators::limit = "The search requires `1` Majorana words, exceeding \"MaxWords\" -> `2`.";
FindEigenoperators::degree = FindConservedOperators::degree;
FindEigenoperators::limit = FindConservedOperators::limit;
FindEigenoperators::frequency = "Supply All or an exact real scalar for \"Frequency\".";
FindEigenoperators::solve = "Could not verify the exact adjoint eigensystem. Try specifying \"Frequency\" or reducing the degree.";
CommutantDimensions::input = "Provide a purely fermionic Hamiltonian with exact algebraic matrix elements and at most `1` modes.";

(* B_A = i^Floor[|A|/2] product_{a in A} gamma_a, in ascending order.
   For overlap k, B_A B_B = (-1)^inversions 2^-k i^p B_{A xor B},
   where p = k - (|A| mod 2)(|B| mod 2). Only odd p contributes to
   -i[B_A,B_B]. Keep ALL output degrees, including those above the cutoff. *)
wordMask[w_] := Total[2^(w-1)];
wordMatrix[terms_, words_, aligned_:False] := Module[
  {masks = wordMask /@ words, odd = Mod[Length /@ words, 2], rows = <||>, row, add, entries},
  (* For [H,O] = omega O reserve the trial words in column order. All
     further rows must vanish independently, even at nonzero frequency. *)
  If[aligned, rows = AssociationThread[masks -> Range[Length[masks]]]];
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

wordProblem[head_, h_, levels_, degree_, parity_, limit_, products_] := Module[
  {data, n, orders, count, reduce, terms, words},
  If[!(degree === All || (IntegerQ[degree] && degree >= 0)) || !MemberQ[{1,-1,All}, parity],
    Message[head::degree, degree, parity]; Throw[$Failed, invalid]];
  data = modeData[levels, {}];
  n = 2 Length[data["Modes"]];
  orders = Select[Range[If[degree === All, n, Min[degree, n]]], parity === All || (-1)^# == parity &];
  reduce = TrueQ[products] && orders =!= {};
  count = If[reduce, 2^n-1, Total[Binomial[n, orders]]];
  If[!TrueQ[count <= limit], Message[head::limit, count, limit]; Throw[$Failed, invalid]];
  terms = majoranaTerms[h, data];
  words = Flatten[Subsets[Range[n], {#}] & /@ If[reduce, Range[n], orders], 1];
  {data, terms, words, orders, reduce}
];

(* Rightmost pivots exhibit the filtration by maximum Majorana degree. *)
degreeRows[v_] := Reverse[RowReduce[Reverse /@ v], {1,2}];
wordPivots[v_] := (Length[#]+1-First[FirstPosition[Reverse[#], 1, Missing[], {1}]] &) /@ v;

Options[FindConservedOperators] = {"Parity" -> 1, "MaxWords" -> 1024, "ReduceProducts" -> False};
FindConservedOperators[h_, levels_List, opts:OptionsPattern[]] :=
  FindConservedOperators[h, levels, 4, opts];
FindConservedOperators[h_, levels_List, degree:Except[_Rule | _RuleDelayed], OptionsPattern[]] :=
 Catch[Module[
  {data, orders, reduce, count, terms, words, matrix, vectors, pivots, degrees, ops, result,
   keep, rows, cols},
  {data, terms, words, orders, reduce} = wordProblem[FindConservedOperators, h, levels, degree,
    OptionValue["Parity"], OptionValue["MaxWords"], OptionValue["ReduceProducts"]];
  count = Length[words];
  vectors = pivots = degrees = keep = {};
  If[count > 0,
    matrix = wordMatrix[terms, words];
    vectors = wordKernel[matrix];
    If[vectors =!= {},
      vectors = degreeRows[vectors];
      pivots = wordPivots[vectors];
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

badEigenoperators[] := (Message[FindEigenoperators::solve]; Throw[$Failed, invalid]);

(* Write -i ad_H as a rectangular matrix (A; C). Only the largest
   A-invariant subspace of ker C can contain eigenoperators. If the rows
   of R are a reduced basis, the pivot rows of A.R^T give the candidate
   action on coordinates. Remove the directions whose image leaves R,
   iterating until the whole space closes. No Fock matrix is needed. *)
closedWordSystem[m_] := Module[
  {n = Last[Dimensions[m]], a, r, piv, image, core, residual, k},
  a = Take[m, n];
  If[Length[m] == n, Return[{Normal[a], IdentityMatrix[n, SparseArray]}]];
  r = wordKernel[Drop[m, n]];
  While[r =!= {},
    (* Cancel algebraic factors between elimination steps, in particular
       the radicals in superconducting hopping phases. *)
    r = RowReduce[Simplify[r]];
    piv = First[FirstPosition[#, 1]] & /@ r;
    image = a . Transpose[r];
    core = Simplify[image[[piv]]];
    residual = Simplify[image - Transpose[r] . core];
    If[AllTrue[Flatten[residual], zeroQ], Return[{core, r}]];
    k = wordKernel[SparseArray[residual]];
    If[Length[k] >= Length[r], badEigenoperators[]];
    r = If[k === {}, {}, k . r]
  ];
  {{}, {}}
];

wordEigenspaces[terms_, words_, frequency_] := Module[
  {m = wordMatrix[terms, words, True], id, core, basis, eig, values, vectors, rows, w},
  id = SparseArray[Band[{1,1}] -> 1, Dimensions[m]];
  If[frequency =!= All,
    rows = wordKernel[If[frequency === 0, m, I m - frequency id]];
    Return[If[rows === {}, {}, {{frequency, degreeRows[rows]}}]]];
  {core, basis} = closedWordSystem[m];
  If[basis === {}, Return[{}]];
  eig = Eigensystem[I core];
  If[!MatchQ[eig, {_List, _List}] || !FreeQ[eig, _?InexactNumberQ], badEigenoperators[]];
  {values, vectors} = eig;
  If[Length[values] != Length[core] || Dimensions[vectors] =!= Dimensions[core], badEigenoperators[]];
  values = RootReduce /@ values;
  Table[
    w = values[[First[ids]]];
    rows = degreeRows[vectors[[ids]] . basis];
    (* degreeRows reverses the rows, so any dependent vector gives a leading zero row. *)
    If[AllTrue[First[rows], zeroQ] || !validKernelQ[I m - w id, rows], badEigenoperators[]];
    {w, rows}, {ids, GatherBy[Range[Length[values]], values[[#]] &]}]
];

Options[FindEigenoperators] = {"Parity" -> All, "Frequency" -> All, "MaxWords" -> 1024};
FindEigenoperators[h_, levels_List, opts:OptionsPattern[]] :=
  FindEigenoperators[h, levels, 2, opts];
FindEigenoperators[h_, levels_List, degree:Except[_Rule | _RuleDelayed], OptionsPattern[]] :=
 Catch[Module[
  {frequency = OptionValue["Frequency"], data, terms, words, orders, groups, solutions,
   vectors, values, row, degrees},
  If[frequency =!= All && (!TrueQ[isnumericQ[frequency]] || !FreeQ[frequency, _?InexactNumberQ] ||
     !zeroQ[frequency-Conjugate[frequency]]),
    Message[FindEigenoperators::frequency]; Return[$Failed]];
  {data, terms, words} = Take[wordProblem[FindEigenoperators, h, levels, degree,
    OptionValue["Parity"], OptionValue["MaxWords"], False], 3];
  orders = Length /@ words;
  groups = GatherBy[Range[Length[words]], OddQ[orders[[#]]] &];
  solutions = Flatten[Last[Reap[Do[
    row = ConstantArray[0, Length[words]];
    Do[row[[ids]] = v; Sow[{First[space], row}],
      {space, wordEigenspaces[terms, words[[ids]], frequency]}, {v, Last[space]}],
    {ids, groups}]]], 1];
  values = First /@ solutions;
  vectors = Last /@ solutions;
  (* Cancel phase identities before expanding the words in Dirac fields. *)
  If[!FreeQ[vectors, _Sin | _Cos], vectors = Simplify[vectors]];
  degrees = orders[[wordPivots[vectors]]];
  Join[KeyTake[data, {"Levels", "Modes"}],
    <|"Words" -> words, "Coefficients" -> vectors, "Frequencies" -> values,
      "Degrees" -> degrees, "Parities" -> (-1)^degrees, "Dimension" -> Length[vectors],
      "Operators" -> wordOperators[vectors, words, data["Modes"]]|>]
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
