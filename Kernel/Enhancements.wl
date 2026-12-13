FindSymmetryEnhancements::poly = "Expected a polynomial family in distinct real parameters `1`, with all other coefficients fixed to exact numbers.";
FindSymmetryEnhancements::solve = "Could not isolate all real roots of the rank certificate `1`.";
FindSymmetryEnhancements::region = "Could not decide whether `1` has a real solution.";
FindSymmetryEnhancements::limit = "Elimination requires more than `1` branches. Increase \"MaxBranches\" or fix some parameters.";

polynomialProblem[h_, levels_, spins_, params_] := Module[{data, m, n, coeffs},
  If[!MatchQ[params, {__Symbol}] || !DuplicateFreeQ[params] || AnyTrue[params, NumericQ] ||
     !FreeQ[{levels, spins}, Alternatives @@ params],
    Message[FindSymmetryEnhancements::poly, params]; Throw[$Failed, invalid]];
  {data, m} = problem[h, levels, spins];
  n = Length[data["Planes"]];
  coeffs = If[n == 0, {}, DeleteDuplicates[m["NonzeroValues"]]];
  If[!AllTrue[coeffs, PolynomialQ[#, params] &&
      AllTrue[Last /@ CoefficientRules[#, params], NumericQ] &],
    Message[FindSymmetryEnhancements::poly, params]; Throw[$Failed, invalid]];
  {n, m}
];

(* A nonzero maximal minor certifies generic rank. Every rank drop is a
   root of this polynomial; testing the full matrix removes false positives.
   Never specialize a generic kernel, which can have singular denominators. *)
Options[FindSymmetryEnhancements] = {"Spins" -> {}, "MaxBranches" -> 256};
FindSymmetryEnhancements[h_, levels_List, {x_Symbol}, opts:OptionsPattern[]] :=
  FindSymmetryEnhancements[h, levels, x, opts];
FindSymmetryEnhancements[h_, levels_List, x_Symbol, OptionsPattern[]] := Catch[Module[
  {m, cols, rows, rank, n, minor, solutions, candidates, points},
  {n, m} = polynomialProblem[h, levels, OptionValue["Spins"], {x}];
  (* ReplaceAll must see scalar entries, including those in a SparseArray. *)
  m = Normal[m];
  cols = If[n == 0, {}, pivotColumns[m]];
  rank = Length[cols];
  minor = If[rank == 0 || FreeQ[m, x], 1,
    rows = pivotColumns[Transpose[m[[All, cols]]]];
    Factor[Det[m[[rows, cols]]]]];
  solutions = Solve[minor == 0, x, Reals];
  If[!ListQ[solutions] || solutions === {{}},
    Message[FindSymmetryEnhancements::solve, minor]; Return[$Failed]];
  candidates = DeleteDuplicates[(x /. # &) /@ solutions];
  points = Table[<|"Value" -> pt, "Dimension" -> n-MatrixRank[m /. x -> pt]|>, {pt, candidates}];
  <|"Parameter" -> x, "GenericDimension" -> n-rank,
    "Enhancements" -> Select[points, #["Dimension"] > n-rank &]|>
], invalid];

(* A real polynomial pivot can vanish on a whole manifold, including an
   intersection with a previous zero locus. Branch before dividing. On the
   zero branch only the pivot term disappears, not the rest of the row.
   Keep rows as sparse linear forms in q[i] so a substitution acts only
   on constraints containing the eliminated coefficient. *)
rankRegions[m_, n_, params_, limit_] := Module[
  {q, rows, feasible, split, walk, cases = 1, leaves, dimension, groups, compact},
  If[!TrueQ[limit >= 1], Message[FindSymmetryEnhancements::limit, limit]; Throw[$Failed, invalid]];
  rows = If[n == 0, {}, DeleteCases[DeleteDuplicates[Normal[m . Array[q, n]]], 0]];
  feasible[False] = False;
  feasible[True] = True;
  feasible[condition_] := feasible[condition] = With[{vars = params},
    With[{answer = Resolve[Exists[vars, condition], Reals]},
      If[!BooleanQ[answer],
        Message[FindSymmetryEnhancements::region, condition]; Throw[$Failed, invalid]];
      answer]];
  (* Remove nonzero numerical factors and multiplicities from the test. *)
  split[p_] := split[p] = Times @@ Select[First /@ FactorList[p], !NumericQ[#] &];
  walk[input_, domain_, free_] := Module[
    {eqs = input, cond = domain, dim = free, index, eq, cols, pivot, p, rest, test, rule},
    While[eqs =!= {},
      (* Reconsider the sparsity after each pivot to limit polynomial growth. *)
      index = First[Ordering[LeafCount /@ eqs, 1]];
      eq = eqs[[index]]; eqs = Delete[eqs, index];
      If[eq === 0, Continue[]];
      cols = DeleteDuplicates[Cases[eq, _q, {0, Infinity}]];
      pivot = First[MinimalBy[cols, LeafCount[Coefficient[eq, #]] &]];
      p = Coefficient[eq, pivot];
      rest = eq /. pivot -> 0;
      test = If[NumericQ[p], zeroQ[p], split[p] == 0];
      If[feasible[cond && test],
        If[!feasible[cond && !test],
          If[rest =!= 0, eqs = Prepend[eqs, rest]]; Continue[]];
        If[++cases > limit,
          Message[FindSymmetryEnhancements::limit, limit]; Throw[$Failed, invalid]];
        walk[Prepend[eqs, rest], cond && test, dim];
        cond = cond && !test];
      rule = pivot -> -rest/p;
      eqs = If[rest === 0, eqs /. rule,
        Map[If[FreeQ[#, pivot], #, Numerator[Together[# /. rule]]] &, eqs]];
      eqs = DeleteCases[eqs, 0];
      dim--];
    Sow[<|"Condition" -> cond, "Dimension" -> dim|>]
  ];
  leaves = First[Last[Reap[walk[rows, True, n]]]];
  dimension = Min[Lookup[leaves, "Dimension"]];
  (* A pivot may vanish without changing rank. Unite such branches before
     simplifying, retaining implicit equations when they are shorter. *)
  compact[cond_] := With[{real = Element[params, Reals]},
    First[MinimalBy[{Simplify[Reduce[cond, params, Reals], real],
      Simplify[cond, real], cond}, LeafCount]]];
  leaves = Select[leaves, #["Dimension"] > dimension &];
  groups = GroupBy[leaves, (#["Dimension"] &) -> (#["Condition"] &), Apply[Or]];
  <|"Parameters" -> params, "GenericDimension" -> dimension,
    "Enhancements" -> KeyValueMap[<|"Condition" -> compact[#2], "Dimension" -> #1|> &,
      KeySort[groups]]|>
];

FindSymmetryEnhancements[h_, levels_List, params_List, OptionsPattern[]] := Catch[Module[
  {n, m},
  {n, m} = polynomialProblem[h, levels, OptionValue["Spins"], params];
  rankRegions[m, n, params, OptionValue["MaxBranches"]]
], invalid];
