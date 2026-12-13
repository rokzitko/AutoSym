VerificationTest[
  Module[{dir = CreateDirectory[], h, result, ref, energies, exact},
    h = AndersonZBW[d[],f[7],u,v];
    result = ExportNRGModel[dir,h,{f[7],d[]},{f[7]}, "Parameters" -> <|u -> 3,v -> 1|>];
    ref = Import[FileNameJoin[{dir,"validation","expected.json"}],"RawJSON"];
    DeleteDirectory[dir,DeleteContents -> True];
    energies = Sort[Flatten[Lookup[First[ref["shells"]]["sectors"],"energies"]]];
    exact = Flatten[{(3-Sqrt[73])/4, ConstantArray[-1/2,4], ConstantArray[0,3],
      ConstantArray[3/2,3], ConstantArray[2,4], (3+Sqrt[73])/4}];
    {result["SymmetryType"], First[result["CompatibleTypes"]], result["RejectedTypes"]["ISO"],
      result["Orbitals"][f[7]], Lookup[ref["shells"],"states"], Max[Abs[energies-exact]] < 10^-13,
      Sort[Keys[result["Requests"]]]}],
  {"QS","ISO","operator n_d","f[0]",{16,64},True,{"specd","specs","spect"}},
  TestID -> "NRG handoff: literal Anderson energies and the symmetry cost of requesting charge response"]

VerificationTest[
  Module[{dir = CreateDirectory[], ref, seed, gaps, means},
    ExportNRGModel[dir,10^20+number[d[]],{d[],f[0]},{f[0]},
      "Observables" -> <|"N" -> number[d[]]|>,"Correlators" -> {}];
    ref = Import[FileNameJoin[{dir,"validation","expected.json"}],"RawJSON"];
    DeleteDirectory[dir,DeleteContents -> True];
    seed = First[ref["shells"]];
    gaps = Sort[Flatten[Lookup[seed["sectors"],"gaps"]]];
    means = (#["custom"]["asN"]-2/(1+Exp[1/#["omega"]])) & /@ ref["shells"];
    {seed["ground"] == 10^20, gaps == Join[ConstantArray[0,4],ConstantArray[1,8],ConstantArray[2,4]],
      Max[Abs[means]] < 10^-13}],
  {True,True,True},
  TestID -> "NRG handoff: a large scalar offset preserves the atomic gaps and both Gibbs averages"]

VerificationTest[
  Module[{dir = CreateDirectory[], result, ref, response, t, z, value, gamma = 1/5, band = 3/2, xi},
    result = ExportNRGModel[dir, v hop[d[],f[0]], {d[],f[0]}, {f[0]},
      "BandRescale" -> band, "HybridizationWidths" -> <|v -> gamma|>,
      "Observables" -> <|"A" -> d[]|>];
    ref = Import[FileNameJoin[{dir,"validation","expected.json"}],"RawJSON"];
    DeleteDirectory[dir,DeleteContents -> True];
    response = First[ref["spectra"]];
    t = response["matsubara"]; z = I t[[All,1]];
    (* Resolvent of the three-orbital one-body hopping matrix. *)
    xi = band/(Sqrt[7] Log[2]);
    value = 1/(z - (2 band gamma/Pi)/(z-xi^2/z));
    {result["SymmetryType"], Abs[ref["chain"]["xi"][[1,1]]-xi] < 10^-14,
      Abs[Total[response["weights"][[All,1]]]-1] < 10^-13,
      Max[Abs[t[[All,2]]+I t[[All,3]]-value]] < 10^-13}],
  {"ISO",True,True,True},
  TestID -> "NRG handoff: flat-band width and first-shell Green function from the noninteracting resolvent"]

VerificationTest[
  Block[{BASIS}, Module[{levels = {f[1],d[],f[-1]}, states, matrix, h, operators},
    states = nonebasisvc[levels][[1,2]];
    matrix = AutoSym`Private`nrgOccupationMatrix[levels,List @@@ states];
    h = AndreevPairZBW[d[],{f[-1],f[1]},2,1/4,1/5,1/3,1/10,Pi/2];
    operators = {h, 0, 7/3, d[CR,UP], nc[d[CR,DO],number[f[-1],UP]-1/2],
      spinspin[d[],f[1]], bcs[2+I,f[1]], current[f[1],f[-1]]};
    AllTrue[operators, Max[Abs[Normal[matrix[#] - N[matrixrepresentationvcsparse[#,states]]]]] < 10^-14 &]]],
  True, TestID -> "NRG handoff: independent occupation matrices agree with SNEG including signs and phases"]

VerificationTest[
  Module[{dir = CreateDirectory[], run, result, h = hop[d[],f[1]]+number[d[]]},
    run[name_,op_,opts___] := ExportNRGModel[FileNameJoin[{dir,name}],op,{d[],f[1]},{f[1]},
      "Validation" -> False, opts];
    result = {run["paired",h,"Pairing" -> 1/5]["Requests"]["specd"],
      run["axial",h+spinz[d[]]/4]["Requests"]["specd"],
      run["transverse",h,"Observables" -> <|"X" -> spinx[d[]]|>]["SymmetryType"],
      run["mixed",h+spinx[d[]],"Pairing" -> I/4]["Requests"]["specd"],
      run["empty",0,"Observables" -> <||>]["Requests"]};
    DeleteDirectory[dir,DeleteContents -> True]; result],
  {{"asA_d-asA_d","asA_d-asHole_d"}, {"asA_d-asA_d-u","asA_d-asA_d-d"}, "QSZ4",
    {"asA_d_u-asA_d_u","asA_d_d-asA_d_d","asA_d_u-asHole_d_u","asA_d_d-asHole_d_d"}, <||>},
  TestID -> "NRG handoff: tail symmetry, spin-resolved fields, transverse and anomalous responses"]

VerificationTest[
  Module[{dir = CreateDirectory[], run, result},
    run[name_,h_,opts___] := Module[{path = FileNameJoin[{dir,name}]},
      ExportNRGModel[path,h,{d[],f[0]},{f[0]},"Parameters" -> <|u -> -1|>,opts];
      StringContainsQ[Import[FileNameJoin[{path,"validation","param"}],"Text"],#] & /@
        {"options=COMPLEX","diag=zheevd"}];
    result = {run["h",genhop[Sqrt[u],d[],f[0]]],
      run["op",hop[d[],f[0]],"Observables" -> <|"B" -> Sqrt[u] {d[CR,UP],d[CR,DO]}|>]};
    DeleteDirectory[dir,DeleteContents -> True]; result],
  {{True,True},{True,True}},
  TestID -> "NRG handoff: evaluated model and observable coefficients can require complex arithmetic"]

VerificationTest[
  Module[{dir = CreateDirectory[], try, results, existing},
    try[opts___] := Quiet[ExportNRGModel[dir,hop[d[],f[0]],{d[],f[0]},{f[0]},opts]];
    results = {try["MaxModes" -> 5], try["Pairing" -> {1,2}], try["HybridizationWidths" -> <|v -> -1|>],
      try["SymmetryType" -> "QS","Pairing" -> 1], try["Observables" -> <|"A" -> f[1]|>],
      try["Observables" -> <|"Even" -> {number[d[]],0}|>], try["Correlators" -> {{"A_d","n_d"}}],
      try["SymmetryType" -> "QS","Observables" -> <|"Bad" -> {d[CR,UP],-d[CR,DO]}|>],
      try["Observables" -> <|"Bad" -> nc[d[CR,UP],f[AN,0,UP]]|>],
      try["Bath" -> "Unknown"], try["Nmax" -> 0], try["z" -> 1/2],
      try["HybridizationWidths" -> <|v -> 1/10|>],
      Quiet[ExportNRGModel[dir,hop[d[],f[0]]/v,{d[],f[0]},{f[0]},
        "Parameters" -> <|v -> 0|>,"Validation" -> False]]};
    existing = FileNames[All,dir];
    Export[FileNameJoin[{dir,"param"}],"sentinel","Text"];
    AppendTo[results,try[]];
    AppendTo[existing,Import[FileNameJoin[{dir,"param"}],"Text"]];
    DeleteDirectory[dir,DeleteContents -> True];
    {results,existing}],
  {ConstantArray[$Failed,15],{"sentinel"}},
  TestID -> "NRG handoff: reject broken tensors, inconsistent inputs and an occupied directory before writing"]
