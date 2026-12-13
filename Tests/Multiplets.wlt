(* Invert the Wigner-Eckart expansion with 3j symbols, then rotate the
   resulting copy matrices back into the original SNEG Fock basis. *)
reconstructsQ[basis_, op_, elements_] := Block[{BASIS}, Module[
  {multiplets = basis["Multiplets"], direct, reconstructed, bra, ket, mb, mk, t, cg},
  makebasis[basis["Levels"]];
  direct = Normal[matrixrepresentationvcsparse[op, basis["FockStates"]]];
  reconstructed = ConstantArray[0, Dimensions[direct]];
  Do[
    bra = multiplets[[r["Bra"]]]; ket = multiplets[[r["Ket"]]];
    Do[
      mb = bra["Projections"][[s]]; mk = mb - r["Component"];
      t = FirstPosition[ket["Projections"], mk, Missing[], {1}];
      If[MissingQ[t], Continue[]];
      cg = Product[With[{j = ket["Spins"][[a]], k = r["Ranks"][[a]], l = bra["Spins"][[a]]},
        (-1)^(j-k+mb[[a]]) Sqrt[2 l+1] ThreeJSymbol[
          {j,mk[[a]]}, {k,r["Component"][[a]]}, {l,-mb[[a]]}]], {a, Length[mb]}];
      reconstructed += cg Transpose[bra["Vectors"][[s]]] . r["Matrix"] .
        Conjugate[ket["Vectors"][[First[t]]]],
      {s, bra["Dimension"]}],
    {r, elements}];
  AllTrue[Flatten[Simplify[reconstructed - direct]], # === 0 &]
]];

VerificationTest[
  Module[{b, up, down, triplet, original = makebasis[{f[5]}]},
    b = MultipletBasis[FindSymmetries[HubbardAtom[d[], 2, 1/3], {d[]}]];
    up = ReducedMatrixElements[b, d[CR,UP]];
    down = ReducedMatrixElements[b, d[CR,DO]];
    triplet = {-spinplus[d[]]/Sqrt[2], spinz[d[]], spinminus[d[]]/Sqrt[2]};
    {b["JPlus"], Sort[Flatten[Lookup[up, "Matrix"]]] === Sort[{1,-Sqrt[2]}],
     Lookup[up, "Matrix"] === Lookup[down, "Matrix"],
     Union[Lookup[up, "Component"]], Union[Lookup[down, "Component"]],
     Table[Lookup[First[ReducedMatrixElements[b, op]], {"Ranks", "Component", "Matrix"}],
       {op, triplet}], BASIS === original}],
  {{spinplus[d[]]}, True, True, {{1/2}}, {{-1/2}},
   Table[{{1}, {m}, {{Sqrt[3]/2}}}, {m,1,-1,-1}], True},
  TestID -> "Atomic spinors and spherical spin: signs and ket-operator-bra normalization"]

VerificationTest[
  Module[{h = AndersonZBW[d[], f[], u, v], r, b, m, blocks, probe, elements},
    r = FindSymmetries[h, {d[], f[]}];
    b = MultipletBasis[r];
    m = b["Multiplets"];
    blocks = ReducedMatrixElements[b, h];
    probe = 3 I spinx[d[]] + u number[d[]] + z d[CR,UP] - (1-I) f[AN,DO] +
      nc[spinplus[d[]], spinplus[f[]]];
    elements = ReducedMatrixElements[b, probe];
    {Lookup[IrrepDecomposition[r], "States"] ===
       (Expand[First[#["Vectors"]] . b["FockStates"]] & /@ m),
     AllTrue[blocks, #["Bra"] == #["Ket"] && #["Ranks"] == {0,0} &],
     Sort[Dimensions /@ Lookup[blocks, "Matrix"]], reconstructsQ[b, h, blocks],
     Length[Union[Lookup[elements, "Ranks"]]], reconstructsQ[b, probe, elements]}],
  {True, True, {{1,1},{2,2},{2,2}}, True, 5, True},
  TestID -> "Spin and isospin: reconstruct H and a reducible tensor with repeated multiplets"]

VerificationTest[
  Module[{h = AndersonZBW[d[], f[], 3, 1], b, m, blocks},
    b = MultipletBasis[FindSymmetries[h, {d[], f[]}], "Hamiltonian" -> h];
    m = b["Multiplets"];
    blocks = ReducedMatrixElements[b, h];
    {SelectFirst[m, #["Spins"] == {0,0} &]["Energies"],
     SelectFirst[m, #["Spins"] == {1/2,1/2} &]["Energies"],
     AllTrue[blocks, #["Bra"] == #["Ket"] &&
       #["Matrix"] == DiagonalMatrix[m[[#["Bra"]]]["Energies"]] &],
     reconstructsQ[b, d[CR,UP], ReducedMatrixElements[b, d[CR,UP]]]}],
  {{(3-Sqrt[73])/4, (3+Sqrt[73])/4}, {-1/2, 2}, True, True},
  TestID -> "Anderson: diagonalize copies and reconstruct creation in the energy basis"]

VerificationTest[
  Module[{r, h, b, energies},
    r = FindSymmetries[AndersonZBW[d[], f[], 3, 1, 1], {d[], f[]}];
    h = genhop[3+4 I, d[], f[]];
    b = MultipletBasis[r, "Hamiltonian" -> h];
    energies = Flatten[ConstantArray[#["Energies"], #["Dimension"]] & /@ b["Multiplets"]];
    {Tally[Sort[energies]], reconstructsQ[b, h, ReducedMatrixElements[b, h]]}],
  {{{-10,1},{-5,4},{0,6},{5,4},{10,1}}, True},
  TestID -> "Complex hopping: two spin-degenerate orbitals at energies +/-5"]

VerificationTest[
  Module[{r, b, nrg, phases, sameSpinor},
    r = FindSymmetries[AndersonZBW[d[], f[], 3, 1], {d[], f[]}];
    b = MultipletBasis[r];
    phases = If[# === spinplus[d[]] + spinplus[f[]], 1, -1] & /@ b["JPlus"];
    nrg = MultipletBasis[r, "LadderPhases" -> phases];
    sameSpinor[basis_, a_, p_] := SameQ @@
      (Map[KeyDrop[#, "Component"] &, ReducedMatrixElements[basis, #]] & /@
        {a[CR,UP], a[CR,DO], p a[AN,DO], -p a[AN,UP]});
    {MemberQ[b["JPlus"], isospinplus[d[]] - isospinplus[f[]]],
     MemberQ[nrg["JPlus"], isospinplus[d[],-1] + isospinplus[f[],0]],
     sameSpinor[b, d, 1], sameSpinor[b, f, -1],
     sameSpinor[nrg, d, -1], sameSpinor[nrg, f, 1]}],
  ConstantArray[True, 6],
  TestID -> "All four Nambu components in first-site and one-channel nrginit isospin gauges"]

VerificationTest[
  Module[{h, b, op, elements},
    h = isozsq[d[]] + matrixhop[IdentityMatrix[2] + I PauliX, d[], f[]] +
      bcs[2-I, f[]] + number[d[]];
    b = MultipletBasis[FindSymmetries[h, {d[], f[]}], "LadderPhases" -> {I}];
    op = d[CR,UP] + I f[AN,DO];
    elements = ReducedMatrixElements[b, op];
    {ConservedQ[h, First[b["JPlus"]]], Union[Lookup[elements, "Ranks"]],
     Union[Lookup[elements, "Component"]], reconstructsQ[b, op, elements],
     reconstructsQ[b, h, ReducedMatrixElements[b, h]]}],
  {True, {{1/2}}, {{-1/2},{1/2}}, True, True},
  TestID -> "Hidden spin with complex hopping, pairing, ladders and ket coefficients"]

VerificationTest[
  Module[{b, empty, element},
    b = MultipletBasis[FindSymmetries[number[c[]], {c[]}]];
    empty = MultipletBasis[FindSymmetries[0, {}]];
    element = First[ReducedMatrixElements[b, c[CR]]];
    {Lookup[b["Multiplets"], "Charges"], Lookup[element, {"Ranks", "Component", "Matrix"}],
     ReducedMatrixElements[b, 0], reconstructsQ[empty, 1, ReducedMatrixElements[empty, 1]]}],
  {{{-1/2},{1/2}}, {{}, {}, {{1}}}, {}, True},
  TestID -> "Abelian charges and scalar operator on the vacuum"]

VerificationTest[
  Module[{r = FindSymmetries[HubbardAtom[d[], 2, 1/3], {d[]}], b},
    b = MultipletBasis[r];
    Quiet[{MultipletBasis[FindSymmetries[0, c /@ Range[3]]],
      MultipletBasis[r, "MaxModes" -> 1], MultipletBasis[r, "LadderPhases" -> {2}],
      MultipletBasis[r, "LadderPhases" -> {}], ReducedMatrixElements[b, f[CR,UP]],
      ReducedMatrixElements[b, 1.5 spinz[d[]]], ReducedMatrixElements[r, 1],
      MultipletBasis[r, "Hamiltonian" -> u number[d[]]],
      MultipletBasis[r, "Hamiltonian" -> bcs[d[]]],
      MultipletBasis[r, "Hamiltonian" -> spinz[d[]]]}]],
  ConstantArray[$Failed, 10],
  TestID -> "Reject unsupported algebras, phases, inputs and broken multiplets"]
