VerificationTest[
  Module[{file = CreateTemporary[], seed, rows, at, scale},
    seed = NRGSeed[NRGSymmetry[10^20 + HubbardAtom[d[], 2], {d[]}, {d[]},
      "Chain" -> "ParticleHoleSymmetric"]];
    ExportNRGData[file, seed, <|"Xi" -> {{1/2,10^-25}}|>];
    rows = Import[file, "Table"];
    DeleteFile[file];
    at[tag_] := First[FirstPosition[rows, tag, Missing[], {1}]];
    scale = N[1/(Sqrt[2] Log[2])];
    {rows[[at[{"#!9"}]+1]], rows[[at[{"e"}]+1,1]] == 10^20,
     Abs[scale rows[[at[{"f",0,0}]-1,1]] - 1] < 10^-15,
     rows[[at[{"z"}]+2]] == {1/2,10^-25,0}}],
  {{1,2,2}, True, True, True},
  TestID -> "NRG data: subtract a large common offset exactly before rescaling the atomic gap"]

VerificationTest[
  Module[{file = CreateTemporary[], levels = {d[], f[]}, seed, rows, tables, gap = (2+I)/4},
    seed = NRGSeed[NRGSymmetry[0, levels, levels, "Chain" -> "Superconducting", "Polarized" -> True]];
    ExportNRGData[file, seed, <|"Xi" -> Partition[Range[8], 2], "Zeta" -> -Partition[Range[8], 2],
      "Delta" -> {{gap,0},{0,-gap}}|>];
    rows = Import[file, "Table"];
    DeleteFile[file];
    tables[tag_] := With[{i = First[FirstPosition[rows, {tag}, Missing[], {1}]]},
      rows[[i+2;;i+16;;2]]];
    {MemberQ[rows, {"#","COMPLEX"}], Cases[rows, {"f",_,_}],
     tables["z"][[All,2]] == {2,4,6,8,-1,-3,-5,-7},
     tables["Z"][[1;;4,2;;3]] == {{"(0.5,0.25)",0},{0,"(-0.5,-0.25)"},
       {"(0.5,0.25)",0},{0,"(-0.5,-0.25)"}}}],
  {True, {{"f",0,0},{"f",1,0}}, True, True},
  TestID -> "NRG data: polarized two-channel order, bond versus site indexing and complex singlet pairing"]

VerificationTest[
  Module[{file = CreateTemporary[], seed, rows, values},
    seed = NRGSeed[NRGSymmetry[HubbardAtom[d[], 2], {d[]}, {d[]}]];
    ExportNRGData[file, seed, <|"Xi" -> {{1/2}}|>,
      "Doublets" -> <|"A" -> d[], "X" -> I nc[d[CR,UP], 1-number[d[],DO]], "Zero" -> 0|>,
      "Triplets" -> <|"S" -> spinz[d[]]|>];
    rows = Import[file, "Table"];
    DeleteFile[file];
    values[tag_] := With[{i = First[FirstPosition[rows, {tag}, Missing[], {1}]]},
      rows[[i+3;;i+1+2 rows[[i+1,1]];;2,1]]];
    {MemberQ[rows, {"#","COMPLEX"}], values["dA"] == N[{1,-Sqrt[2]}],
      values["dX"] == {"(0.,1.)",0}, values["dZero"] == {0,0}, values["tS"] == N[{0,Sqrt[3]/2,0}]}],
  ConstantArray[True, 5],
  TestID -> "NRG data: atomic QS reduced creator, projected Hubbard transition and spin vector"]

VerificationTest[
  Module[{file = CreateTemporary[], triplet, iso, axial, iso2},
    triplet[type_, levels_, op_] := Module[{seed, rows, at},
      seed = NRGSeed[NRGSymmetry[0, levels, levels, "Chain" -> "ParticleHoleSymmetric", "SymmetryType" -> type]];
      ExportNRGData[file, seed, <|"Xi" -> ConstantArray[{1/2}, Length[levels]]|>,
        "Triplets" -> <|"S" -> op|>];
      rows = Import[file, "Table"];
      at[tag_] := First[FirstPosition[rows, {tag}, Missing[], {1}]];
      rows[[at["tS"]+1;;at["z"]-1]]
    ];
    iso = triplet["ISO", {d[]}, spinz[d[]]];
    axial = triplet["ISOSZ", {d[]}, spinx[d[]]];
    iso2 = triplet["ISO2", {d[],f[]}, spinz[d[]]];
    DeleteFile[file];
    {iso == {{2},{1,2,1,2},{Sqrt[3]/2},{2,1,2,1},{0}},
     axial == {{5},{1,0,1,0},{0},{1,0,1,2},{1/2},{1,2,1,0},{1/2},{1,2,1,2},{0},{2,1,2,1},{0}},
     First[iso2] == {6} && Cases[iso2, {_,_,_,_}] ==
       {{1,1,1,1},{1,1,1,3},{1,3,1,1},{1,3,1,3},{2,2,2,2},{3,1,3,1}}}],
  {True, True, True},
  TestID -> "NRG data: spin triplets preserve isospin, with unscaled components and zero blocks"]

VerificationTest[
  Module[{file = CreateTemporary[], seed, rows, at},
    seed = NRGSeed[NRGSymmetry[0, {d[]}, {d[]}, "SymmetryType" -> "QSZ4"]];
    ExportNRGData[file, seed, <|"Xi" -> {{1/2}}|>,
      "Doublets" -> <|"A" -> d[], "U" -> d[CR,UP]|>,
      "Triplets" -> <|"X" -> spinx[d[]], "Sp" -> spinplus[d[]]|>];
    rows = Import[file, "Table"];
    DeleteFile[file];
    at[tag_] := First[FirstPosition[rows, {tag}, Missing[], {1}]];
    {rows[[at["dA"]+{3,5,7,9},1]] == {1,1,1,-1},
      rows[[at["dU"]+{3,5,7,9},1]] == {0,1,1,0},
      rows[[at["tX"]+Range[5]]] == {{2},{0,0,0,2},{1/2},{0,2,0,0},{1/2}},
      rows[[at["tSp"]+{3,5},1]] == {0,1}}],
  ConstantArray[True, 4],
  TestID -> "NRG data: spin-filtered creation and transverse transfers modulo four, including zero blocks"]

VerificationTest[
  Module[{file = CreateTemporary[], seed, rejected, write, up = d[CR,UP]},
    seed = NRGSeed[NRGSymmetry[0, {d[],f[]}, {f[]}]];
    write[opts__] := ExportNRGData[file, seed, <|"Xi" -> {{1/2}}|>, opts];
    Export[file, "original", "Text"];
    rejected = Quiet[Join[
      Table[write["Doublets" -> <|"A" -> op|>], {op, {d[CR,DO], d[AN,DO], up+d[CR,DO],
        nc[up, spinz[f[]]], f[CR,1,UP], 0.5 up, v up}}],
      Table[write["Triplets" -> <|"S" -> op|>], {op, {spinx[d[]], spinz[d[]]+number[f[]],
        nc[spinz[d[]], spinz[f[]]]}}],
      {write["Doublets" -> {d[]}], write["Triplets" -> <|"S-S" -> spinz[d[]]|>],
       write["Doublets" -> <|"A" -> d[]|>, "Scalars" -> <|"A" -> 1|>]}]];
    With[{result = {AllTrue[rejected, # === $Failed &], Import[file, "Text"]}},
      DeleteFile[file]; result]],
  {True, "original"},
  TestID -> "NRG data: reject wrong projections, rank admixtures, invalid coefficients and ambiguous names"]

VerificationTest[
  Module[{file = CreateTemporary[], seed, write, axial, rejected},
    seed[type_] := NRGSeed[NRGSymmetry[0, {d[]}, {d[]},
      "Chain" -> "ParticleHoleSymmetric", "SymmetryType" -> type]];
    write[type_, opt_] := ExportNRGData[file, seed[type], <|"Xi" -> {{1/2}}|>, opt];
    axial = NRGSeed[NRGSymmetry[0, {d[],f[]}, {f[]},
      "Chain" -> "ParticleHoleSymmetric", "SymmetryType" -> "ISOSZ"]];
    rejected = Quiet[Join[
      Table[write[type, "Doublets" -> <|"A" -> d[]|>], {type, {"U1","SU2","P"}}],
      {write["ISO", "Doublets" -> <|"A" -> d[AN,DO]|>],
       write["ISO", "Triplets" -> <|"S" -> spinx[d[]]|>],
       write["ISO", "Triplets" -> <|"S" -> isospinz[d[]]|>],
       write["ISOSZ", "Triplets" -> <|"S" -> spinz[d[]]|>],
       ExportNRGData[file, axial, <|"Xi" -> {{1/2}}|>,
         "Triplets" -> <|"S" -> nc[isospinz[d[]], spinx[f[]]]|>],
       write["SU2", "Triplets" -> <|"S" -> spinz[d[]]|>],
       write["QSZ", "Triplets" -> <|"S" -> spinz[d[]]|>]}]];
    DeleteFile[file];
    AllTrue[rejected, # === $Failed &]],
  True,
  TestID -> "NRG data: require explicit fields without spin labels and reject wrong spin or isospin tensors"]

VerificationTest[
  Module[{file = CreateTemporary[], seed, valid, rejected},
    seed = NRGSeed[NRGSymmetry[HubbardAtom[d[], 2], {d[]}, {d[]},
      "Chain" -> "ParticleHoleSymmetric"]];
    valid = <|"Xi" -> {{1/2}}|>;
    Export[file, "original", "Text"];
    rejected = Quiet[Join[
      Table[ExportNRGData[file, seed, bad], {bad, {<||>, <|"Xi" -> {{}}|>, <|"Xi" -> {{1},{2}}|>,
        <|"Xi" -> {{v}}|>, <|"Xi" -> {{I}}|>, <|"Xi" -> {{10^-400}}|>,
        Append[valid, "Zeta" -> {{1,2}}], Append[valid, "Zeta" -> {{10^-25}}],
        Append[valid, "Delta" -> {{1}}], Append[valid, "Kappa" -> {{1}}]}}],
      Table[ExportNRGData[file, seed, valid, opt], {opt, {"Lambda" -> 1, "z" -> 0,
        "BandRescale" -> -1, "Discretization" -> "X", "Scalars" -> <|"n" -> number[d[]]|>,
        "Scalars" -> <|"sz" -> spinz[d[]]|>, "Scalars" -> <|"a" -> I isozsq[d[]]|>,
        "Scalars" -> <|"bad name" -> 0|>}}],
      {ExportNRGData[file, KeyDrop[seed, "FBlocks"], valid]}]];
    With[{result = {AllTrue[rejected, # === $Failed &], Import[file, "Text"]}},
      DeleteFile[file]; result]],
  {True, "original"},
  TestID -> "NRG data: reject inconsistent tables, scales and observables before opening the destination"]
