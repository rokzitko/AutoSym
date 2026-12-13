(* Compare the actual real loci, irrespective of how Reduce writes them. *)
sameRegions[scan_Association, generic_, expected_Association] := Module[{actual},
  actual = Association[(#["Dimension"] -> #["Condition"] &) /@ scan["Enhancements"]];
  scan["GenericDimension"] === generic &&
    Length[scan["Enhancements"]] == Length[expected] &&
    Sort[Keys[actual]] === Sort[Keys[expected]] &&
    AllTrue[Keys[actual], Reduce[Xor[actual[#], expected[#]], scan["Parameters"], Reals] === False &]
];

VerificationTest[
  Module[{ds = {d[1],d[2]}, fs = {f[1],f[2]}, scan},
    scan = FindSymmetryEnhancements[HundZBW[ds, fs, u, j, 1], Join[ds, fs], {u,j}];
    sameRegions[scan, 9, <|12 -> (j == 0 && u != 0), 13 -> (3 j == 4 u && u != 0),
      21 -> (j == -4 u && u != 0), 64 -> (u == 0 && j == 0)|>]],
  True, TestID -> "Hund (U,J): three enhancement lines and their free-fermion intersection"]

VerificationTest[
  Module[{ds = {d[1],d[2]}, fs = {f[1],f[2]}, scan},
    scan = FindSymmetryEnhancements[HundZBW[ds, fs, 3, 4, 1, {x,y}], Join[ds, fs], {x,y}];
    sameRegions[scan, 5, <|7 -> (x y (x^2-y^2) == 0 && x^2+y^2 != 0),
      13 -> (x == 0 && y == 0)|>]],
  True, TestID -> "Hund detunings: both axes and both diagonals, without double counting"]

VerificationTest[
  Module[{h = AndersonZBW[d[], f[], u, v, x], levels = {d[],f[]}, scan},
    scan = FindSymmetryEnhancements[h, levels, {u,v,x}];
    And @@ Flatten[Table[With[{point = {u -> a, v -> b, x -> c0}},
      With[{hits = Select[scan["Enhancements"], TrueQ[#["Condition"] /. point] &]},
        Length[hits] <= 1 && If[hits === {}, scan["GenericDimension"], First[hits]["Dimension"]] ==
          FindSymmetries[h /. point, levels, "Classify" -> False]["Dimension"]]],
      {a, {0,3}}, {b, {0,1}}, {c0, {0,-1}}]]],
  True, TestID -> "Anderson: compare all U, V, x zero patterns to independent fixed-point searches"]

VerificationTest[
  Module[{fs = {f[1], f[2]}, scan},
    scan = FindSymmetryEnhancements[KondoZBW[s[], fs, {x,j}], fs, {x,j}, "Spins" -> {s[]}];
    sameRegions[scan, 9, <|12 -> (x j == 0 && x != j), 13 -> (x == j && x != 0),
      31 -> (x == 0 && j == 0)|>]],
  True, TestID -> "Local spin: equal exchanges enhance symmetry, opposite exchanges do not"]

VerificationTest[
  Module[{scan, radius = x^2+y^2},
    scan[g_] := FindSymmetryEnhancements[g, {d[]}, {x,y}];
    {sameRegions[scan[(radius-1)^2 number[d[]]], 4, <|6 -> (radius == 1)|>],
     sameRegions[scan[(radius+1) number[d[]]], 4, <||>],
     sameRegions[scan[x number[d[]] + y bcs[d[]]], 4, <|6 -> (radius == 0)|>],
     sameRegions[FindSymmetryEnhancements[0, {}, {x,y}], 0, <||>]}],
  {True, True, True, True}, TestID -> "Nonlinear real loci, repeated factors, vanishing pivot and empty family"]

VerificationTest[
  Quiet[{
    FindSymmetryEnhancements[x number[d[]], {d[]}, {x,x}],
    FindSymmetryEnhancements[x u number[d[]], {d[]}, {x,j}],
    FindSymmetryEnhancements[Sin[x] number[d[]], {d[]}, {x,j}],
    FindSymmetryEnhancements[x number[d[]], {d[]}, {x,j}, "MaxBranches" -> 1]}],
  ConstantArray[$Failed, 4], TestID -> "Reject invalid multi-parameter searches and partial branch trees"]

VerificationTest[
  Module[{fs = {f[-1], f[1]}, h, scan},
    h = AndreevSpinZBW[d[], fs, 2, 1, 1, wn, ws, Pi];
    scan = FindSymmetryEnhancements[h, Prepend[fs, d[]], {wn,ws}];
    sameRegions[scan, 1, <|2 -> (wn == 0 && ws != 0 && ws^2 != 1),
      3 -> (wn == 0 && ws^2 == 1), 4 -> (wn != 0 && ws == 0), 6 -> (wn == 0 && ws == 0)|>]],
  True, TestID -> "Spin qubit: W_N, W_S plane at pi with an isolated extra generator at |W_S|=gap"]

VerificationTest[
  Module[{fs = {f[-1], f[1]}, h, scan},
    (* Here tau V = +/-gap at tau = +/-5. *)
    h = AndreevPairZBW[d[], fs, 2, 1, 1/5, lambda, tau, Pi];
    scan = FindSymmetryEnhancements[h, Prepend[fs, d[]], {lambda,tau}];
    sameRegions[scan, 1, <|2 -> (lambda == 1/2 && tau != 0 && tau^2 != 25),
      3 -> (lambda == 1/2 && tau^2 == 25), 4 -> ((lambda == 0 || lambda == 1) && tau != 0),
      6 -> (tau == 0)|>]],
  True, TestID -> "Pair qubit: direct hopping resonances and hidden spin symmetry in the lambda, tau plane"]
