VerificationTest[
  Module[{levels = {d[], f[0]}, h, match, plus, extended},
    h = AndersonZBW[d[], f[0], u, v];
    match[chain_, pol_:False] := NRGSymmetry[h, levels, {f[0]},
      "Chain" -> chain, "Polarized" -> pol];
    plus = First[match["ParticleHoleSymmetric"]["JPlus"]] - isospinplus[f[1]];
    extended = h + hop[f[0], f[1]];
    {match["Normal"]["SymmetryType"], match["Normal", True]["SymmetryType"],
     match["Superconducting"]["SymmetryType"], match["Superconducting", True]["SymmetryType"],
     Lookup[match["ParticleHoleSymmetric"], {"SymmetryType", "IsospinSigns"}],
     ConservedQ[extended, plus], ConservedQ[extended + x number[f[1]], plus]}],
  {"QS", "QSZ", "SPSU2", "SPU1", {"ISO", {-1,1}}, True, False},
  TestID -> "NRG: extend staggered isospin by one Wilson site; an on-site energy breaks it"]

VerificationTest[
  Module[{bath = {f[1],f[2]}, dots = {d[1],d[2]}, h, match, pair},
    h = HundZBW[dots, bath, 3, 1, 1];
    match[type_] := NRGSymmetry[h, Join[dots, bath], bath,
      "Chain" -> "ParticleHoleSymmetric", "SymmetryType" -> type];
    pair[t_] := NRGSymmetry[genhop[t, f[1], f[2]], bath, bath,
      "Chain" -> "ParticleHoleSymmetric"]["SymmetryType"];
    {match["ISO"]["IsospinSigns"], match["ISO2"]["IsospinSigns"],
     AllTrue[Join[match["ISO"]["JPlus"], match["ISO2"]["JPlus"]], ConservedQ[h, #] &],
     pair[1], pair[I], pair[1+I]}],
  {{-1,-1,1,1}, {-1,1,1,-1}, True, "ISO2", "ISO", "QS"},
  TestID -> "NRG: orient independent isospins and distinguish real, imaginary and general hopping"]

VerificationTest[
  Module[{bath = {f[-1],f[1]}, h, k, spin, pair},
    h = KondoZBW[s[], bath, {u,v}];
    k = NRGSymmetry[h, bath, bath, "Spins" -> {s[]}, "Chain" -> "ParticleHoleSymmetric"];
    spin = AndreevSpinZBW[d[], bath, 2, 1, 1, 0, 1, Pi];
    pair = AndreevPairZBW[d[], bath, 2, 1, 1/5, 1/3, 0, Pi/2];
    {k["SymmetryType"], AllTrue[k["JPlus"], ConservedQ[h, #] &],
     Quiet[NRGSeed[k]], Table[NRGSymmetry[op, Prepend[bath, d[]], bath,
       "Chain" -> "Superconducting"]["SymmetryType"], {op, {spin, pair}}]}],
  {"ISO", True, $Failed, {"SPU1","P"}},
  TestID -> "NRG: include the Kondo moment and distinguish physical from hidden Andreev spin"]

VerificationTest[
  Module[{levels = {d[], f[]}, flip, h, seed, sector},
    flip = nc[spinplus[d[]], spinplus[f[]]];
    h = flip + conj[flip];
    seed = NRGSeed[NRGSymmetry[h, levels, {f[]}]];
    sector = SelectFirst[seed["Multiplets"], #["Invar"] == {0,3} &];
    {seed["SymmetryType"], sector["Energies"],
     Table[NRGSymmetry[op, levels, {f[]}]["SymmetryType"],
       {op, {h + bcs[d[]], h + spinx[d[]], h + spinx[d[]] + bcs[d[]]}}]}],
  {"QSZ4", {-1,1}, {"SPZ4","U1","P"}},
  TestID -> "NRG: a double spin flip mixes Sz=+/-1 in the same SSZ mod 4 sector"]

(* Independent nrginit convention: use only the highest bra and ket.
   Depending on the two changes of projection, the same reduced block
   must reproduce a creator or a signed, opposite-spin annihilator. *)
nrgNambuQ[seed_] := Block[{BASIS}, Module[
  {m = seed["Multiplets"], states = seed["FockStates"], channelQ},
  makebasis[seed["Levels"]];
  channelQ[i_, a_[idx___]] := Module[{blocks, sign, fields, bra, ket, delta, cg, op, direct},
    blocks = seed["FBlocks"][[i,1]];
    sign = seed["IsospinSigns"][[First[FirstPosition[seed["Levels"], a[idx]]]]];
    fields = {{a[CR,idx,UP], a[CR,idx,DO]}, {sign a[AN,idx,DO], -sign a[AN,idx,UP]}};
    Length[blocks] > 0 && AllTrue[blocks, Function[b,
      bra = m[[b["Bra"]]]; ket = m[[b["Ket"]]];
      delta = bra["Spins"] - ket["Spins"];
      cg = Times @@ MapThread[ClebschGordan[{#1,#1}, {1/2,#2}, {#3,#3}] &,
        {ket["Spins"], delta, bra["Spins"]}];
      op = Extract[fields, 3/2 - delta];
      direct = Conjugate[First[bra["Vectors"]]] . matrixrepresentationvcsparse[op, states] .
        Transpose[First[ket["Vectors"]]];
      Simplify[direct == cg b["Matrix"]]]]
  ];
  And @@ MapIndexed[channelQ[First[#2], #1] &, seed["Channels"]]
]];

VerificationTest[
  Module[{levels = {d[], f[]}, h, seed, other, original = makebasis[{d[5]}]},
    h = AndersonZBW[d[], f[], 3, 1];
    seed = NRGSeed[NRGSymmetry[h, levels, {f[]}, "Chain" -> "ParticleHoleSymmetric"]];
    other = NRGSeed[NRGSymmetry[hop @@ levels, levels, levels, "Chain" -> "ParticleHoleSymmetric"]];
    {seed["QuantumNumbers"], Lookup[seed["Multiplets"], "Invar"],
     Lookup[seed["Multiplets"], "Energies"], Length[seed["FBlocks"][[1,1]]],
     nrgNambuQ[seed], other["SymmetryType"], nrgNambuQ[other], BASIS === original}],
  {{"II","SS"}, {{1,1},{1,3},{2,2},{3,1}},
   {{(3-Sqrt[73])/4,(3+Sqrt[73])/4}, {0}, {-1/2,2}, {3/2}}, 6, True, "ISO2", True, True},
  TestID -> "NRG: ISO energies and reduced boundary blocks in both channel gauges"]

VerificationTest[
  Module[{h = HubbardAtom[d[], 2], seed, check, up = d[CR,UP], down = d[CR,DO]},
    seed[type_] := NRGSeed[NRGSymmetry[h, {d[]}, {d[]},
      "Chain" -> "ParticleHoleSymmetric", "SymmetryType" -> type]];
    check[type_, fields_] := Module[{b = seed[type], slots},
      slots = First[b["FBlocks"]];
      Length[slots] == Length[fields] && And @@ MapThread[reconstructsQ[b, #1, #2] &, {fields, slots}]
    ];
    {Lookup[seed["QS"]["Multiplets"], "Invar"],
     check["P", {down, up, conj[down], conj[up]}],
     AllTrue[{"U1","SU2"}, check[#, {up, down}] &],
     AllTrue[{"QS","SPSU2","ISO"}, check[#, {up}] &],
     AllTrue[{"QSZ","QSZ4","SPU1","SPZ4","ISOSZ"}, check[#, {up+down}] &]}],
  {{{-1,1},{0,2},{1,1}}, True, True, True, True},
  TestID -> "NRG: charge and spin labels, separate and combined boundary slots"]

VerificationTest[
  Module[{vacuum},
    vacuum[levels_] := Module[{seed, sector},
      seed = NRGSeed[NRGSymmetry[Total[number /@ levels], levels, {d[]}, "SymmetryType" -> "P"]];
      sector = SelectFirst[seed["Multiplets"], MemberQ[#["Energies"], 0] &];
      Lookup[sector, {"Invar", "Parity"}]
    ];
    {vacuum[{d[]}], vacuum[{d[], f[]}]}],
  {{{1},1}, {{-1},1}},
  TestID -> "NRG: the vacuum has physical parity +1 but P depends on the number of levels"]

VerificationTest[
  Module[{r = NRGSymmetry[0, {d[],f[]}, {f[]}]},
    Quiet[{NRGSymmetry[0, {d[]}, {}], NRGSymmetry[0, {d[]}, {f[]}],
      NRGSymmetry[0, {d[]}, {d,d[]}], NRGSymmetry[0, {c[]}, {c[]}],
      NRGSymmetry[0, {d[]}, {d[]}, "Chain" -> "Unknown"],
      NRGSymmetry[spinx[d[]], {d[]}, {d[]}, "SymmetryType" -> "QS"],
      NRGSymmetry[0, {d[]}, {d[]}, "SymmetryType" -> "ISO"],
      NRGSeed[r, "MaxModes" -> 3], NRGSeed[NRGSymmetry[u number[d[]], {d[]}, {d[]}]]}]],
  ConstantArray[$Failed, 9], TestID -> "NRG: reject invalid channels, broken symmetry and unsuitable seeds"]
