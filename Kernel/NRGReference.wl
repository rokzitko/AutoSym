(* Independent exact diagonalization. Work directly on the input SNEG
   polynomials, never on the rendered model, seed, or reduced tensors. *)
If[!TrueQ[fermionQ[nrgNext]], snegfermionoperators[nrgNext]];

nrgReproducer[h_, levels_, ends_, keys_, opts_] := Module[{input},
  input[x_] := ToString[x, InputForm, PageWidth -> Infinity];
  nrgLines[{"(* From the AutoSym source directory, in a fresh kernel. *)",
    "Get[\"AutoSym.wl\"];",
    "snegfermionoperators[" <> StringRiffle[input /@ DeleteDuplicates[Head /@ levels], ", "] <> "];",
    If[keys === {}, {}, "snegrealconstants[" <> StringRiffle[input /@ keys, ", "] <> "];"],
    "With[{result = ExportNRGModel[CreateDirectory[],",
    "  " <> StringRiffle[input /@ Join[{h,levels,ends},opts], ",\n  "] <> "]},",
    "  If[!AssociationQ[result], Exit[1]]; Print[result[\"Directory\"]]];"}]
];

(* Lexicographic occupation vectors in (level, up/down) order. A creator
   picks the empty columns and acquires the parity of all earlier modes.
   The scalar part multiplies the identity, not every matrix entry. *)
nrgOccupationMatrix[levels_, occ_] := Module[
  {fields = Flatten[doublet /@ levels], size = Length[occ], creator, matrices, rules, identity, matrix},
  creator[i_] := Module[{cols, rows, signs},
    cols = Flatten[Position[occ[[All,i]], 0]];
    rows = cols + 2^(Length[fields]-i);
    signs = (-1)^(Total /@ occ[[cols,1;;i-1]]);
    SparseArray[Thread[Transpose[{rows,cols}] -> signs], {size,size}]
  ];
  matrices = creator /@ Range[Length[fields]];
  rules = Join[Thread[(conj /@ fields) -> matrices], Thread[fields -> (Transpose /@ matrices)]];
  identity = IdentityMatrix[size, SparseArray];
  matrix[op_] := Module[{c, result},
    c = op /. Thread[Join[fields,conj /@ fields] -> 0];
    result = If[op === c, c identity, ((op-c) /. Join[{nc -> Dot},rules]) + c identity];
    result = N[result];
    If[Head[result] =!= SparseArray || Dimensions[result] =!= {size,size} ||
       !AllTrue[result["NonzeroValues"], NumberQ], nrgModelFail[ExportNRGModel::ed]];
    result
  ];
  matrix
];

(* In a full shell calculation, every initial state is kept. The final
   FDM sum is just the Gibbs trace of the extended finite Hamiltonian.
   Accumulate one projection-block pair at a time, including the elastic
   term in the zero-frequency bosonic limit. *)
nrgResponse[{tag_, name_, a_, b_}, matrix_, ids_, groups_, e_, v_, p_, t_] := Module[
  {fermion = tag === "d", ma, mb, blocks, freq, term, values, complex, prefix},
  ma = matrix[a]; mb = If[a === b, ma, matrix[b]];
  blocks = DeleteDuplicates[ids[[#]] & /@ ma["NonzeroPositions"]];
  freq = N[Pi t (2 Range[0,3] + Boole[fermion])];
  term[{j_,i_}] := Module[{element, amp, gap, weights, sign, green, elastic},
    element[m_] := Conjugate[v[[j]]] . m[[groups[[j]],groups[[i]]]] . Transpose[v[[i]]];
    amp = element[ma];
    amp = Conjugate[amp] If[a === b, amp, element[mb]];
    gap = Flatten[Outer[Subtract, e[[j]], e[[i]]]];
    weights = Flatten[amp If[fermion, Outer[Plus, p[[j]], p[[i]]], -Outer[Subtract, p[[j]], p[[i]]]]];
    sign = Sign[Chop[gap,10^-10]];
    green[om_] := If[om != 0, Total[weights/(I om-gap)],
      elastic = Total[Pick[Flatten[p[[j]] amp], sign, 0]];
      -Total[Pick[weights, sign, -1|1]/Pick[gap, sign, -1|1]] - elastic/t];
    Join[Table[Total[Pick[weights, sign, s]], {s,-1,1}], green /@ freq]
  ];
  values = Fold[Plus, ConstantArray[0.,7], term /@ blocks];
  complex[z_] := {Re[z], Im[z]};
  prefix = Switch[tag,"s","corr","d","spec","t","spin"];
  <|"prefix" -> prefix, "pair" -> name, "weights" -> (complex /@ Take[values,3]),
    "matsubara" -> MapThread[Prepend[complex[#2],#1] &, {freq,Drop[values,3]}]|>
];

nrgReferenceShell[h_, levels_, labels_, type_, step_, omega_, temperature_, scalars_, spectra_] := Module[
  {occ, matrix, terms, offset, key, sectors, groups, ids, mat, e, v, eig, ground, thermal, norm, mean, heat,
   entropy, weights, p, average, reference, responses},
  occ = Tuples[{0,1}, 2 Length[levels]];
  matrix = nrgOccupationMatrix[levels,occ];
  (* Remove the identity before conversion to machine matrices. Even if
     rounded absolute energies coincide, gaps and Gibbs weights survive. *)
  terms = nrgTerms[h];
  offset = nrgReal[Total[Select[terms,NumericQ]]];
  mat = matrix[Total[Select[terms, Not @* NumericQ]]];
  key[row_] := Module[{q = Total[row]-Length[levels], m = Total[Subtract @@@ Partition[row,2]]},
    labels /. {"Q" -> q, "II" -> q, "SS" -> m, "P" -> (-1)^(q+step+1),
      "SSZ" -> If[StringEndsQ[type,"Z4"], Mod[m+1,4], m+1]}
  ];
  sectors = KeySort[GroupBy[Range[Length[occ]], key[occ[[#]]] &]];
  groups = Values[sectors];
  ids = ConstantArray[0,Length[occ]];
  Do[ids[[groups[[i]]]] = i, {i,Length[groups]}];
  If[!HermitianMatrixQ[mat, Tolerance -> 10^-12] ||
     !AllTrue[mat["NonzeroPositions"], Equal @@ ids[[#]] &], nrgModelFail[ExportNRGModel::ed]];
  eig[idx_] := Eigensystem[Normal[mat[[idx,idx]]]];
  {e,v} = Transpose[eig /@ groups];
  ground = Min[e];
  weights[t_] := Exp[-(e-ground)/t];
  thermal = weights[omega]; norm = Total[Flatten[thermal]]; thermal /= norm;
  mean = Total[Flatten[thermal (e-ground)]]/omega;
  heat = Total[Flatten[thermal ((e-ground)/omega-mean)^2]];
  entropy = Log[norm]+mean;
  average[op_] := Module[{m = matrix[op]},
    Re[Sum[thermal[[i]] . Diagonal[Conjugate[v[[i]]] . m[[groups[[i]],groups[[i]]]] .
      Transpose[v[[i]]]], {i,Length[groups]}]]];
  reference = <|"states" -> Length[occ], "omega" -> omega, "ground" -> ground+offset,
    "sectors" -> MapThread[<|"projection" -> #1, "energies" -> #2+offset, "gaps" -> #2-ground|> &,
      {Keys[sectors],Sort /@ e}],
    "thermal" -> <|"T" -> omega, "S" -> entropy, "C" -> heat|>, "custom" -> (average /@ scalars)|>;
  p = weights[temperature]; p /= Total[Flatten[p]];
  responses = nrgResponse[#,matrix,ids,groups,e,v,p,temperature] & /@ spectra;
  {reference,responses}
];

nrgReference[h_, match_, ops_, rules_, settings_] := Module[
  {levels = match["Levels"], ends = match["Channels"], k = settings["Channels"], next,
   lambda = settings["Lambda"], band = settings["BandRescale"], gaps = settings["Pairing"],
   type = match["SymmetryType"], labels = match["QuantumNumbers"], temperature, scale, xi, extended,
   scalars, spectra, initial, first, chain, result},
  temperature = nrgReal[settings["Temperature"]];
  (* Analytic unscaled flat-band coefficients for Z discretization, z=1. *)
  scale = band (1-1/lambda)/Log[lambda];
  xi[n_] := nrgReal[scale lambda^(-n/2) (1-lambda^(-n-1))/
    Sqrt[(1-lambda^(-2 n-1)) (1-lambda^(-2 n-3))]];
  next = nrgNext /@ Range[k];
  extended = h + xi[0] Total[MapThread[hop, {ends,next}]] + Total[MapThread[bcs,{gaps,next}]];
  scalars = ops["Scalars"] /. rules; spectra = ops["Spectra"] /. rules;
  initial = nrgReferenceShell[h,levels,labels,type,0,nrgReal[scale Sqrt[lambda]],temperature,scalars,{}];
  first = nrgReferenceShell[extended,Join[levels,next],labels,type,1,nrgReal[scale],temperature,scalars,spectra];
  chain = <|"xi" -> ConstantArray[{xi[0],xi[1]}, k], "zeta" -> ConstantArray[0,{k,2}]|>;
  If[settings["SC"],
    chain["delta"] = ConstantArray[{nrgReal[Re[#]],nrgReal[Im[#]]},2] & /@ gaps;
    chain["kappa"] = ConstantArray[0,{k,2}]];
  result = <|"symtype" -> type, "labels" -> labels, "channels" -> k, "chain" -> chain,
    "initializer" -> If[settings["Initializer"] === "Legacy","nrginit","nrginit++"],
    "shells" -> {First[initial],First[first]}, "temperature" -> temperature, "spectra" -> Last[first]|>;
  If[!FreeQ[result, _Complex | Indeterminate | _DirectedInfinity], nrgModelFail[ExportNRGModel::ed]];
  result
];
