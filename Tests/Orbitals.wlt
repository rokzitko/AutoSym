dots2 = {d[1], d[2]};
bath2 = {f[1], f[2]};
levels2 = Join[dots2, bath2];
dots3 = Append[dots2, d[3]];
bath3 = Append[bath2, f[3]];
levels3 = Join[dots3, bath3];

VerificationTest[
  summary[FindSymmetries[SU4ZBW[dots2, bath2, 3, 1, 1], levels2]],
  {16, 4, "u(1) + su(4)"}, TestID -> "SU(4) Anderson including charge"]

VerificationTest[
  Module[{scan = FindSymmetryEnhancements[HundZBW[dots2, bath2, 3, j, 1], levels2, j]},
    {scan["GenericDimension"], Sort[Lookup[#, {"Value", "Dimension"}] & /@ scan["Enhancements"]]}],
  {9, {{-12,21},{0,12},{4,13}}},
  TestID -> "Hund: all real J enhancements at U=3"]

VerificationTest[
  Module[{scan},
    scan = FindSymmetryEnhancements[(x-1) (x+2) number[d[]], {d[]}, x];
    {scan["GenericDimension"], Sort[Lookup[scan["Enhancements"], "Value"]],
     FindSymmetryEnhancements[AndersonZBW[d[], f[], 3, 1, x, 1], {d[], f[]}, x]["Enhancements"]}],
  {4, {-2,1}, {<|"Value" -> 0, "Dimension" -> 4|>}},
  TestID -> "Specialize the full constraint matrix and deduplicate repeated roots"]

VerificationTest[
  Table[summary[FindSymmetries[HundZBW[dots2, bath2, 3, coupling, 1], levels2]],
    {coupling, {1, 0, 4, -12}}],
  {{9, 3, "su(2) + su(2) + su(2)"}, {12, 4, "su(2) + su(2) + su(2) + su(2)"},
   {13, 3, "su(2) + usp(4)"}, {21, 3, "so(7)"}},
  TestID -> "Hund: independent isospins, C2 and B3"]

VerificationTest[
  Module[{h, orbital, pair},
    orbital = hop @@ dots2 + hop @@ bath2;
    pair = anhop @@ dots2 - anhop @@ bath2;
    Table[h = HundZBW[dots2, bath2, 3, 4, 1, detunings];
      {FindSymmetries[h, levels2]["Dimension"], ConservedQ[h, orbital], ConservedQ[h, pair]},
      {detunings, {{1,1}, {1,-1}, {1,2}}}]],
  {{7, True, False}, {7, False, True}, {5, False, False}},
  TestID -> "Hund: opposite detunings exchange orbital and anomalous generators"]

VerificationTest[
  Module[{h, r},
    Table[h = ThreeOrbitalZBW[dots3, bath3, 8, 1, 1, a, 1];
      r = FindSymmetries[h, levels3];
      {Length[r["Planes"]], summary[r],
       ConservedQ[h, current[d[1], d[2]] + current[f[1], f[2]]],
       ConservedQ[h, hop[d[1], d[2]] + hop[f[1], f[2]]]},
      {a, {1,0}}]],
  {{276, {7, 3, "u(1) + su(2) + su(2)"}, True, False},
   {276, {12, 4, "u(1) + su(2) + su(3)"}, True, True}},
  TestID -> "Kanamori vs Dworin-Narath: real rotations vs unitary orbital mixing"]

VerificationTest[
  Module[{model},
    model[uu_, jj_, a_] := ThreeOrbitalZBW[dots3, bath3, uu, jj, 1, a];
    summary[FindSymmetries[#, levels3]] & /@ {model[8,0,1], model[3,1,1], model[3,1,0]}],
  {{36, 6, "u(1) + su(6)"}, {9, 3, "su(2) + su(2) + su(2)"}, {24, 4, "su(2) + usp(6)"}},
  TestID -> "Three orbitals: J=0 and U=3J, including C3 rather than B3"]

VerificationTest[
  Block[{BASIS}, Module[{states, h, multiplets, dims, energies},
    states = Join @@ (Last /@ Select[qszbasisvc[dots3, 1/2], First[First[#]] == -1 &]);
    Table[
      h = ThreeOrbitalZBW[dots3, bath3, 8, 1, 0, a, 1];
      multiplets = IrrepDecomposition[FindSymmetries[h, dots3]];
      dims = Lookup[Select[multiplets,
        Union[Cases[#["States"], vc[n__] :> Total[{n}], Infinity]] === {2} &], "Dimension"];
      energies = Eigenvalues[Normal[matrixrepresentationvcsparse[Expand[h], states]]];
      {Sort[dims], Sort[Tally[energies]]}, {a, {1,0}}]]],
  {{{1,5,9}, {{-7/2,9},{-3/2,5},{3/2,1}}}, {{6,9}, {{-5/2,9},{3/2,6}}}},
  TestID -> "Two-electron atomic irreps and independent exact energies"]

VerificationTest[
  Module[{h, soc},
    (* One-body L.s, not the product of total many-body L and S. *)
    soc = Total[MapThread[matrixhop, {-I {PauliX, PauliY, PauliZ}/2,
      RotateLeft[dots3], RotateRight[dots3]}]];
    Table[h = ThreeOrbitalZBW[dots3, bath3, 8, 1, 1, a, 1];
      Table[FindSymmetries[h + perturbation, levels3, "Classify" -> False]["Dimension"],
        {perturbation, {number[d[3]], hop[d[1], f[1]], soc}}], {a, {1,0}}]],
  {{5,5,4}, {8,8,4}}, TestID -> "Uniaxial crystal field, unequal hybridizations and spin-orbit coupling"]
