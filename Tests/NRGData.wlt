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
