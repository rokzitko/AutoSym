(* End-to-end local models. Optionally keep the generated fixtures by
   setting AUTOSYM_NRG_FIXTURES to a new directory. No saved solver data. *)
root = DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
Get[FileNameJoin[{root,"AutoSym.wl"}]];
Get[FileNameJoin[{root,"Examples","Models.wl"}]];
snegfermionoperators[d,f];
snegrealconstants[u,v,x];

env[name_,default_] := Replace[Environment[name], $Failed -> default];
solver = env["NRG_EXECUTABLE","nrg"];
initializers = {env["NRGINITPP_EXECUTABLE","nrginit++"], env["NRGINIT_EXECUTABLE","nrginit"]};
save = Environment["AUTOSYM_NRG_FIXTURES"];
base = If[save === $Failed, CreateDirectory[], CreateDirectory[ExpandFileName[save]]];
If[!StringQ[base], Exit[1]];
fail[args___] := (Print[args]; Print["Inputs in ",base]; Exit[1]);
count = 0;
check[name_, type_, h_, levels_, ends_, options___] := Module[{dir, model, run},
  dir = FileNameJoin[{base,name}];
  model = ExportNRGModel[dir,h,levels,ends,options];
  If[!AssociationQ[model] || model["SymmetryType"] =!= type, fail[name,": ",model]];
  Do[
    run = RunProcess[{"python3","validation/validate.py","--initializer",init,"--solver",solver},
      ProcessDirectory -> dir];
    If[!AssociationQ[run] || run["ExitCode"] =!= 0, fail[name," ",init,": ",run]];
    WriteString["stdout",name," ",FileNameTake[init]," ",run["StandardOutput"]];
    count++, {init,initializers}]
];

levels = {d[],f[3]}; ends = {f[3]};
siam = AndersonZBW[d[],f[3],3,1];
(* Same physical chain with three reductions. All check the same per-spin
   spectrum and charge fluctuation, with two distinct projection conventions. *)
check["symmetric","QS",AndersonZBW[d[],f[3],u,v],levels,ends,"Parameters" -> <|u -> 3,v -> 1|>];
check["symmetric_iso","ISO",siam,levels,ends,"SymmetryType" -> "ISO"];
check["symmetric_qsz","QSZ",siam,levels,ends,"SymmetryType" -> "QSZ"];
check["asymmetric","QS",siam+(number[d[]]-1)/5,levels,ends];
check["longitudinal","QSZ",AndersonZBW[d[],f[3],u,v,x]+spinz[d[]]/4,levels,ends,
  "Parameters" -> <|u -> 3,x -> 1/7|>, "HybridizationWidths" -> <|v -> 1/5|>, "BandRescale" -> 3/2];
check["transverse","U1",siam+spiny[d[]]/4,levels,ends];
check["isospin_z","ISOSZ",siam+spinz[d[]]/4,levels,ends,"SymmetryType" -> "ISOSZ"];
check["isospin","SU2",siam+spinx[d[]]/4,levels,ends,"SymmetryType" -> "SU2"];
check["opposite_signs","ISO2",hop @@ levels,levels,levels,
  "Observables" -> <|"A" -> d[], "Q" -> isozsq[f[3]]|>];

paired = siam + bcs[1/5-I/7,f[3]];
check["paired","SPSU2",paired,levels,ends,"Pairing" -> 1/5-I/7];
check["split","SPU1",paired+spinz[d[]]/2,levels,ends,"Pairing" -> 1/7-I/5,"BandRescale" -> 2];
flip = nc[spinplus[d[]],spinplus[f[3]]];
check["rhombic","QSZ4",siam+(number[d[]]-1)/5+flip+conj[flip],levels,ends,
  "Observables" -> <|"A" -> d[], "X" -> spinx[d[]]|>];
check["rhombic_paired","SPZ4",paired+flip+conj[flip],levels,ends,"Pairing" -> -1/4];
assisted = HubbardAtom[d[],3] + Sum[nc[1-number[d[],1-s]/3,hop[d[],f[3],s]],{s,{UP,DO}}];
check["assisted","QS",assisted,levels,ends,
  "Observables" -> <|"A" -> d[], "B" -> Table[I nc[d[CR,s],number[d[],1-s]-1/2],{s,{UP,DO}}]|>,
  "Correlators" -> {{"A","A"},{"B","A"}}];

dots = {d[2],d[1]}; leads = {f[-1],f[1]};
parallel = Total[(HubbardAtom[#,4,2/3]+hop[#,f[3]]) & /@ dots] +
  nc[number[d[1]]-1,number[d[2]]-1];
check["parallel","QS",parallel,Join[dots,ends],ends];
check["hund","QS",HundZBW[dots,leads,3,1/2,1/5,{1/7,-1/9}],Join[dots,leads],Reverse[leads]];
check["pair_qubit","P",AndreevPairZBW[d[],leads,2,1/4,1/5,1/3,1/10,Pi/2],
  Prepend[leads,d[]],leads,"Pairing" -> -Exp[I {-Pi/4,Pi/4}]/4];
check["spin_qubit","SPU1",AndreevSpinZBW[d[],leads,2,1/4,1/5,1/9,1/7,Pi/2],
  Prepend[leads,d[]],leads,"Pairing" -> -1/4];
WriteString["stdout",count," handoff runs passed.\n"];
If[save === $Failed, DeleteDirectory[base,DeleteContents -> True], Print["Fixtures: ",base]];
Exit[0];
