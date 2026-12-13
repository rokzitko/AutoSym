VerificationTest[
  Module[{g, elements, lifts, states, mat, verify, original = makebasis[{d[5]}]},
    (* Noncanonical level order, complex coefficients and particle-hole maps.
       Verify the intertwiner against independent SNEG matrices for the CAR. *)
    g = FindDiscreteSymmetries[0, {c[2],c[1]}];
    elements = DiscreteSymmetryElements[g];
    lifts = ManyBodySymmetry[g, #] & /@ elements;
    states = First[lifts]["FockStates"];
    mat[op_] := mat[op] = Normal[matrixrepresentationvcsparse[op, states]];
    verify[l_] := With[{m = Normal[l["Matrix"]]},
      m . ConjugateTranspose[m] == IdentityMatrix[4] &&
      AllTrue[I g["Modes"], Function[op, m . If[l["Antiunitary"], Conjugate[mat[op]], mat[op]] ==
        mat[SymmetryAction[op, l]] . m]]];
    {Length[lifts], BASIS === original, Block[{BASIS}, makebasis[g["Levels"]]; AllTrue[lifts, verify]]}],
  {256, True, True}, TestID -> "All signed two-mode lifts intertwine SNEG fields including K"]

VerificationTest[
  Module[{g, elements, lift, tr, rx, ry, basis, blocks, rows},
    g = FindDiscreteSymmetries[HubbardAtom[d[],3], {d[]}];
    elements = DiscreteSymmetryElements[g];
    lift[images_, anti_] := ManyBodySymmetry[g, SelectFirst[elements,
      #["Antiunitary"] === anti && (g["Modes"] /. #["Rules"]) === images &]];
    tr = lift[{d[AN,DO],-d[AN,UP]}, True];
    rx = lift[I {d[AN,DO],d[AN,UP]}, False];
    ry = lift[{d[AN,DO],-d[AN,UP]}, False];
    basis = DiscreteSymmetryBasis[{ry, SymmetryProduct[tr,tr]}];
    blocks = basis["Blocks"];
    rows = Join @@ Lookup[blocks, "Vectors"];
    {tr["SquareByParity"], tr["KramersParities"], ry["KramersParities"],
     SymmetryProduct[rx,ry]["CommutationByParity"],
     Sort[Length /@ Lookup[blocks, "Vectors"]], rows . ConjugateTranspose[rows] == IdentityMatrix[4],
     AllTrue[SelectionRules[basis, tr], Function[t,
       blocks[[t["Bra"]]]["Weight"] == Conjugate[blocks[[t["Ket"]]]["Weight"]]]],
     Quiet[DiscreteSymmetryBasis[{rx,ry}]]}],
  {<|1 -> 1, -1 -> -1|>, {-1}, {}, <|1 -> 1, -1 -> -1|>, {1,1,2}, True, True, $Failed},
  TestID -> "Kramers and anticommuting pi rotations only on odd states; conjugate labels under T"]

VerificationTest[
  Module[{levels = c /@ Range[3], g, tr, basis, weights, pairs},
    g = FindDiscreteSymmetries[Total[number /@ levels], levels];
    tr = ManyBodySymmetry[g, SelectFirst[DiscreteSymmetryElements[g],
      #["Antiunitary"] && (g["Modes"] /. #["Rules"]) === RotateLeft[g["Modes"]] &]];
    basis = DiscreteSymmetryBasis[SymmetryProduct[tr,tr]];
    weights = First /@ Lookup[basis["Blocks"], "Weight"];
    pairs = SelectionRules[basis, tr];
    {Values[tr["SquareByParity"]], tr["KramersParities"], Length[pairs],
     Count[pairs, t_ /; t["Bra"] != t["Ket"]],
     AllTrue[pairs, weights[[#["Bra"]]] == Conjugate[weights[[#["Ket"]]]] &]}],
  {ConstantArray[Missing["NotScalar"],2], {}, 6, 4, True},
  TestID -> "Nonscalar antiunitary square: resolve the conjugate sectors of a three-cycle"]

VerificationTest[
  Module[{g, lifts, ph, k, product, squared, vacuum},
    g = FindDiscreteSymmetries[0, {c[]}];
    lifts = ManyBodySymmetry[g, #] & /@ DiscreteSymmetryElements[g];
    ph = SelectFirst[lifts, !#["Antiunitary"] && SymmetryAction[c[AN], #] === I c[CR] &];
    k = SelectFirst[lifts, #["Antiunitary"] && SymmetryAction[c[AN], #] === c[AN] &];
    product = SymmetryProduct[k, ph];
    squared = SymmetryProduct[ph, ph];
    vacuum = FindDiscreteSymmetries[0, {}];
    {ph["ParitySign"], Normal[ph["Matrix"]], squared["Phase"], SymmetryProduct[k,squared]["Phase"],
     product["Antiunitary"], SymmetryAction[c[AN], product], Normal[product["Matrix"]],
     product["KramersParities"], ManyBodySymmetry[vacuum, First[vacuum["Generators"]]]["SquareByParity"]}],
  {-1, {{0,-I},{1,0}}, -I, I, True, -I c[CR], {{0,I},{1,0}}, {}, <|1 -> 1|>},
  TestID -> "Parity exchange, vacuum phase, antilinear products and empty Fock space"]

VerificationTest[
  Module[{g, h, ph, k, other},
    g = FindDiscreteSymmetries[0, {c[]}];
    h = FindDiscreteSymmetries[number[c[]], {c[]}];
    ph = SelectFirst[g["Generators"], #["ParitySign"] == -1 && !#["Antiunitary"] &];
    k = ManyBodySymmetry[g, SelectFirst[g["Generators"], #["Antiunitary"] &]];
    other = FindDiscreteSymmetries[0, {c[2]}];
    Quiet[{ManyBodySymmetry[g, ph, "MaxModes" -> 0], ManyBodySymmetry[h, ph],
      ManyBodySymmetry[other, ph], SymmetryProduct[k, ManyBodySymmetry[other, First[other["Generators"]]]],
      DiscreteSymmetryBasis[k], DiscreteSymmetryBasis[ManyBodySymmetry[g, ph]], DiscreteSymmetryBasis[{}]}]],
  ConstantArray[$Failed, 7], TestID -> "Reject invalid group elements, incompatible Fock bases and invalid sector labels"]
