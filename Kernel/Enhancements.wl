FindSymmetryEnhancements::poly = "Expected a polynomial family in the single real parameter `1`, with all other parameters fixed to exact numbers.";
FindSymmetryEnhancements::solve = "Could not isolate all real roots of the rank certificate `1`.";

(* A nonzero maximal minor certifies generic rank. Every rank drop is a
   root of this polynomial; testing the full matrix removes false positives.
   Never specialize a generic kernel, which can have singular denominators. *)
Options[FindSymmetryEnhancements] = {"Spins" -> {}};
FindSymmetryEnhancements[h_, levels_List, {x_Symbol}, opts:OptionsPattern[]] :=
  FindSymmetryEnhancements[h, levels, x, opts];
FindSymmetryEnhancements[h_, levels_List, x_Symbol, OptionsPattern[]] := Catch[Module[
  {data, m, coeffs, cols, rows, rank, n, minor, solutions, candidates, points},
  {data, m} = problem[h, levels, OptionValue["Spins"]];
  n = Length[data["Planes"]];
  coeffs = If[n == 0, {}, DeleteDuplicates[m["NonzeroValues"]]];
  If[!AllTrue[coeffs, PolynomialQ[#, x] && AllTrue[CoefficientList[#, x], NumericQ] &],
    Message[FindSymmetryEnhancements::poly, x]; Return[$Failed]];
  (* ReplaceAll must see scalar entries, including those in a SparseArray. *)
  m = Normal[m];
  cols = If[n == 0, {}, pivotColumns[m]];
  rank = Length[cols];
  minor = If[rank == 0 || FreeQ[coeffs, x], 1,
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
