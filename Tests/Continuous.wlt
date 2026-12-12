(* Independent reference in the complexified Dirac basis. Normal ordering
   can produce scalar pieces in the commutators, so include those as well. *)
directDimension[h_, levels_] := Block[{BASIS}, Module[{a, pairs, comm, m},
  a = makebasis[levels];
  pairs = nc @@@ Subsets[Join[a, conj /@ a], {2}];
  comm = Expand[komutator[h, pairs]];
  m = CoefficientArrays[comm, DeleteDuplicates[Cases[comm, _nc, Infinity]]];
  Length[pairs] - MatrixRank[Join[Transpose[{Normal[First[m]]}], Normal[Last[m]], 2]]
]];

VerificationTest[
  {summary[FindSymmetries[HubbardAtom[d[], u], {d}]],
   summary[FindSymmetries[HubbardAtom[d[], u, x], {d[]}]]},
  {{6, 2, "su(2) + su(2)"}, {4, 2, "u(1) + su(2)"}},
  TestID -> "Hubbard atom: charge SU(2) at x=0"]

VerificationTest[
  Module[{h = AndersonZBW[d[], f[], u, v], r, g},
    r = FindSymmetries[h, {d[], f[]}];
    g = r["Generators"];
    {summary[r], conserved[h, r],
     ConservedQ[h, isospinplus[d[]] - isospinplus[f[]]],
     ConservedQ[h, isospinplus[d[]] + isospinplus[f[]]],
     And @@ Flatten[Table[Expand[komutator[g[[a]], g[[b]]] -
       I r["StructureConstants"][[a,b]] . g] === 0, {a,6}, {b,6}]]}],
  {{6, 2, "su(2) + su(2)"}, True, True, False, True},
  TestID -> "Anderson: staggered isospin and all Lie brackets"]

VerificationTest[
  Module[{r, b, states, irreps, probe, blocks, original},
    original = makebasis[{f[5]}];
    r = FindSymmetries[AndersonZBW[d[], f[], 3, 1], {d[], f[]}];
    b = SymmetryAdaptedBasis[r];
    blocks = b["Blocks"];
    states = Join @@ Lookup[blocks, "Vectors"];
    irreps = IrrepDecomposition[r];
    probe = SelectionRules[b, d[CR, UP]];
    {states . ConjugateTranspose[states] == IdentityMatrix[16],
     Sort[Lookup[#, {"Dimension", "Multiplicity"}] & /@ irreps],
     Length[probe] > 0 && AllTrue[probe,
       blocks[[#["Bra"]]]["Parity"] == -blocks[[#["Ket"]]]["Parity"] &],
     SelectionRules[b, 0], BASIS === original}],
  {True, {{1,2},{3,1},{3,1},{4,2}}, True, {}, True},
  TestID -> "Anderson: orthonormal weights, irreps, parity and SNEG basis restoration"]

VerificationTest[
  Module[{levels = {d[], f[]}, h, broken, r},
    h = isozsq[d[]] + genhop[3+I, d[], f[]] + bcs[2-I, f[]];
    broken = h + spinz[d[]] + spinx[f[]] + number[d[]];
    Table[r = FindSymmetries[op, levels];
      {summary[r], directDimension[op, levels], conserved[op, r]},
      {op, {h, h + number[d[]], broken}}]],
  {{{4, 2, "u(1) + su(2)"}, 4, True}, {{3, 1, "su(2)"}, 3, True},
    {{0, 0, "0"}, 0, True}},
  TestID -> "Superconducting Anderson: complex pair and hopping phases vs direct SNEG"]

VerificationTest[
  Module[{h, r},
    h = isozsq[d[]] + genhop[z, d[], f[]];
    r = FindSymmetries[h, {d[], f[]}, "Classify" -> False];
    {r["Dimension"], AllTrue[r["Generators"], ConservedQ[h, #] &]}],
  {6, True}, TestID -> "Complex symbolic hopping and parameter-dependent generators"]

VerificationTest[
  Module[{h, ph, r},
    ph = {f[t_, UP] :> I (1-2 t) f[1-t, UP]};
    h = Expand[AndersonZBW[d[], f[], 3, 1, 2] /. ph];
    r = FindSymmetries[h, {f[], d[]}];
    {summary[r], conserved[h, r], ConservedQ[h, number[d[]] + number[f[]]],
     ConservedQ[h, (spinplus[d[]] + spinplus[f[]]) /. ph]}],
  {{4, 2, "u(1) + su(2)"}, True, False, True},
  TestID -> "Canonical change of variables: hidden spin and reversed level order"]

VerificationTest[
  Module[{t, h, r},
    (* One-particle energies +1,-1,+1. Reversing the negative mode gives
       three equal energies; the required rotation depends on phi. *)
    t = nc[c[CR,1], c[AN,2]];
    h = Cos[phi] (number[c[1]]-number[c[2]]) + Sin[phi] (t+conj[t]) + number[c[3]];
    r = FindSymmetries[h, c /@ Range[3], "Classify" -> False];
    {r["Dimension"], AllTrue[r["Generators"], ConservedQ[h, #] &]}],
  {9, True}, TestID -> "Recover all of u(3) when a fixed-angle kernel fails the symbolic check"]

VerificationTest[
  Module[{bath = {f[1], f[2]}, h, r},
    h = KondoZBW[s[], bath, {1, 1}];
    r = FindSymmetries[h, bath, "Spins" -> {s[]}];
    {summary[r], conserved[h, r], ConservedQ[h, s[3] + Total[spinz /@ bath]],
     summary[FindSymmetries[KondoZBW[s[], bath, {1,2}], bath, "Spins" -> {s[]}]]}],
  {{13, 3, "su(2) + usp(4)"}, True, True, {9, 3, "su(2) + su(2) + su(2)"}},
  TestID -> "Two-channel Kondo: rotate the local moment and break channel symmetry"]

VerificationTest[
  Module[{r = FindSymmetries[0, {}], p},
    p = FindSymmetryEnhancements[1, {}, x];
    {summary[r], Lookup[IrrepDecomposition[r], "Dimension"], p["Enhancements"],
     FindSymmetries[0, {c[]}]["Generators"],
     FindSymmetries[0, {c[1], c[2], c[3]}, "Classify" -> False]["Dimension"]}],
  {{0, 0, "0"}, {1}, {}, {number[c[]] - 1/2}, 15},
  TestID -> "Empty Fock space, constants and Majorana normalization"]

VerificationTest[
  Module[{g, elements, p = 1 - 2 number[c[]]},
    g = FindDiscreteSymmetries[0, {c[]}];
    elements = DiscreteSymmetryElements[g];
    {g["Order"], Count[Lookup[elements, "ParitySign"], -1],
     AllTrue[elements, Expand[SymmetryAction[p, #] - #["ParitySign"] p] === 0 &]}],
  {16, 8, True}, TestID -> "Parity-changing canonical maps, including antiunitaries"]

VerificationTest[
  Quiet[{
    FindSymmetries[I number[d[]], {d[]}],
    FindSymmetries[genhop[2. + I, d[], f[]], {d[], f[]}],
    FindSymmetries[hop[d[], f[]], {d[]}],
    FindSymmetries[0, {d, d[]}],
    FindSymmetries[c[CR] + c[AN], {c[]}],
    FindSymmetryEnhancements[x u number[d[]], {d[]}, x],
    SelectionRules[SymmetryAdaptedBasis[FindSymmetries[0, {d[]}]], number[f[]]],
    FindDiscreteSymmetries[0, {d[]}, "MaxNodes" -> 1],
    DiscreteSymmetryElements[FindDiscreteSymmetries[0, {c[]}], "MaxOrder" -> 2]}],
  ConstantArray[$Failed, 9], TestID -> "Invalid inputs and search cutoffs fail explicitly"]
