dots7 = {d[1], d[2]};
levels7 = Join[dots7, {f[1], f[2]}];
pair7 = nc[d[CR,1,UP], d[CR,2,DO]] - nc[d[CR,1,DO], d[CR,2,UP]];
vector7 = {spinz[d[1]] - spinz[d[2]],
  Sum[nc[d[CR,1,s], d[AN,2,s]] + nc[d[CR,2,s], d[AN,1,s]], {s, {UP, DO}}]/2,
  (pair7 + conj[pair7])/2};

(* Independent reference: Lehmann weights of <A(t) B> in the Gibbs state
   at inverse temperature beta, from a machine-precision diagonalization.
   All pairs share the eigenvalues, hence the frequency bins. *)
lehmannData[h_, levels_, pairs_, beta_] := Block[{BASIS}, Module[
  {states, matrix, vals, vecs, frequencies, rotate},
  makebasis[levels];
  states = nonebasisvc[levels][[1,2]];
  matrix[op_] := N[Normal[matrixrepresentationvcsparse[op, states]]];
  {vals, vecs} = Eigensystem[matrix[h]];
  vecs = Orthogonalize[vecs];
  vals = vals - Min[vals];
  frequencies = Flatten[Round[Outer[Plus, -vals, vals], 10^-8]];
  rotate[op_] := rotate[op] = Chop[Conjugate[vecs] . matrix[op] . Transpose[vecs], 10^-12];
  Table[With[{a = rotate[First[p]], b = rotate[Last[p]]},
    Sort[Select[Normal[GroupBy[Transpose[{frequencies,
      Flatten[Exp[-beta vals] a Transpose[b]]/Total[Exp[-beta vals]]}], First -> Last, Total]],
      Abs[Last[#]] > 10^-12 &]]],
    {p, pairs}]
]];
sameLehmannQ[x_, y_] := Length[x] == Length[y] && (First /@ x) == (First /@ y) &&
  Max[Abs[(Last /@ x) - (Last /@ y)], 0] < 10^-10;

multipletSummary[m_] := Sort[Lookup[#, {"Parity", "Dimension", "Multiplicity", "Degrees"}] & /@
  m["Multiplets"]];

(* Cartan weights of every component, using SNEG commutators directly. *)
weightsQ[m_] := AllTrue[m["Multiplets"], Function[mm, AllTrue[Range[mm["Dimension"]], Function[p,
  AllTrue[mm["Operators"][[p]], Function[o, AllTrue[Range[Length[m["CartanGenerators"]]],
    Expand[komutator[m["CartanGenerators"][[#]], o] - mm["Weights"][[p,#]] o] === 0 &]]]]]]];

unitaryQ[m_] := With[{rows = Flatten[Lookup[m["Multiplets"], "Coefficients"], 2]},
  Length[rows] == Length[m["Words"]] &&
    AllTrue[Flatten[Simplify[rows . ConjugateTranspose[rows]] - IdentityMatrix[Length[rows]]],
      # === 0 &]];

VerificationTest[
  Module[{m = OperatorMultiplets[FindSymmetries[HubbardAtom[d[], 2], {d[]}], {d[]}, All]},
    {m["LieAlgebra"], Length[m["Words"]], multipletSummary[m], weightsQ[m], unitaryQ[m],
     Sort[Lookup[m["Multiplets"], "DynkinLabels"]]}],
  {"su(2) + su(2)", 15,
   {{-1, 4, 2, {1, 3}}, {1, 1, 1, {4}}, {1, 3, 1, {2}}, {1, 3, 1, {2}}}, True, True,
   {{0,0}, {0,2}, {1,1}, {2,0}}},
  TestID -> "Hubbard atom: fields and composite fields share the (2,2) copies"]

VerificationTest[
  Module[{m = OperatorMultiplets[FindSymmetries[AndersonZBW[d[], f[], u, v], {d[], f[]}], {d[]}],
    sig},
    sig = CorrelatorSignature[m, #] &;
    {multipletSummary[m],
     SameQ @@ (sig /@ {spinx[d[]], spiny[d[]], spinz[d[]]}),
     CorrelatorSignature[m, spinz[d[]], isospinz[d[]]],
     CorrelatorSignature[m, d[AN,UP], d[CR,UP]] === CorrelatorSignature[m, d[CR,DO], d[AN,DO]],
     CorrelatorSignature[m, d[AN,UP], d[AN,DO]],
     sig[number[d[]]] === sig[2 isospinz[d[]]], Values[sig[spinz[d[]]]]}],
  {{{-1, 4, 1, {1}}, {1, 3, 1, {2}}, {1, 3, 1, {2}}}, True, <||>, True, <||>, True, {{{1/2}}}},
  TestID -> "Anderson: spin isotropy, particle-hole symmetry and vanishing cross correlators"]

VerificationTest[
  Module[{h = AndersonZBW[d[], f[], 3, 1], m, e, mixtures, sig, data},
    m = OperatorMultiplets[FindSymmetries[h, {d[], f[]}], {d[]}, 3, "Parity" -> -1];
    e = First[m["Multiplets"]]["Operators"];
    (* Equal and opposite relative coefficients of the degree-1 and degree-3 copies. *)
    mixtures = {2 e[[1,1]] + (1+I) e[[1,2]], 2 e[[4,1]] + (1+I) e[[4,2]],
      2 e[[4,1]] - (1+I) e[[4,2]]};
    sig = CorrelatorSignature[m, #] & /@ mixtures;
    data = lehmannData[h, {d[], f[]}, Join[{#, conj[#]} & /@ mixtures,
      {{e[[2,1]], conj[e[[2,2]]]}, {e[[3,1]], conj[e[[3,2]]]}}], 1/2];
    {multipletSummary[m], unitaryQ[m], sig[[1]] === sig[[2]], sig[[1]] === sig[[3]],
     sameLehmannQ[data[[1]], data[[2]]], sameLehmannQ[data[[1]], data[[3]]],
     CorrelatorSignature[m, e[[2,1]], conj[e[[2,2]]]] ===
       CorrelatorSignature[m, e[[3,1]], conj[e[[3,2]]]], sameLehmannQ[data[[4]], data[[5]]]}],
  {{{-1, 4, 2, {1, 3}}}, True, True, False, True, False, True, True},
  TestID -> "Repeated copies are aligned: exact Lehmann sums for mixed degrees"]

VerificationTest[
  Module[{h = HundZBW[dots7, {f[1], f[2]}, 3, -12, 1], r, m, sig, data},
    r = FindSymmetries[h, levels7];
    m = OperatorMultiplets[r, dots7];
    sig = CorrelatorSignature[m, #] & /@ Append[vector7, spinz[d[1]] + spinz[d[2]]];
    data = lehmannData[h, levels7, Join[{#, #} & /@ Append[vector7, spinz[d[1]] + spinz[d[2]]],
      {{First[vector7], spinz[d[1]] + spinz[d[2]]}, {vector7[[1]], vector7[[2]]}}], 1/2];
    {r["LieAlgebra"], multipletSummary[m], Sort[Lookup[m["Multiplets"], "DynkinLabels"]],
     weightsQ[m], sig, sameLehmannQ[data[[1]], data[[2]]], sameLehmannQ[data[[1]], data[[3]]],
     sameLehmannQ[data[[1]], data[[4]]], data[[5]], data[[6]]}],
  {"so(7)", {{-1, 8, 1, {1}}, {1, 7, 1, {2}}, {1, 21, 1, {2}}},
   {{0,0,1}, {0,1,0}, {1,0,0}}, True,
   {<|2 -> {{1}}|>, <|2 -> {{1}}|>, <|2 -> {{1}}|>, <|3 -> {{1}}|>},
   True, True, False, {}, {}},
  TestID -> "Spin(7): orbital spin, hopping and pairing in one vector multiplet"]

VerificationTest[
  Module[{r = FindSymmetries[HundZBW[dots7, {f[1], f[2]}, 3, -12, 1], levels7], m},
    m = OperatorMultiplets[r, dots7, 4, "Parity" -> 1];
    {Length[m["Words"]], multipletSummary[m], Sort[Lookup[m["Multiplets"], "DynkinLabels"]]}],
  {98, {{1, 1, 1, {4}}, {1, 7, 2, {2, 4}}, {1, 21, 1, {2}}, {1, 27, 1, {4}}, {1, 35, 1, {4}}},
   {{0,0,0}, {0,0,2}, {0,1,0}, {1,0,0}, {2,0,0}}},
  TestID -> "Spin(7): quartic operators 1+7+27+35"]

VerificationTest[
  Module[{levels = {d[], f[]}, h0 = AndersonZBW[d[], f[], 3, 1, 0, 2], delta, probes, run, bog,
    fields},
    delta = nc[d[AN,DO], d[AN,UP]];
    probes = {number[d[]] - 1, I (delta - conj[delta]), delta + conj[delta]};
    (* Charge versus pair phase, and charge versus pair amplitude. *)
    run[h_] := With[{m = OperatorMultiplets[FindSymmetries[h, levels], {d[]}],
        data = lehmannData[h, levels, {#, #} & /@ probes, 1/2]},
      {SameQ @@ (CorrelatorSignature[m, #] & /@ Most[probes]),
       CorrelatorSignature[m, First[probes]] === CorrelatorSignature[m, Last[probes]],
       data[[1]] =!= {} && sameLehmannQ[data[[1]], data[[2]]], sameLehmannQ[data[[1]], data[[3]]]}];
    bog = {d[AN,UP] + d[CR,DO], d[AN,UP] - d[CR,DO]};
    fields = OperatorMultiplets[FindSymmetries[h0, levels], {d[]}, 1];
    {run /@ {h0, h0 + (spinz[d[]] + spinz[f[]])/3, h0 + number[d[]] - 1},
     CorrelatorSignature[fields, First[bog], conj[Last[bog]]],
     CorrelatorSignature[fields, d[AN,UP]] === CorrelatorSignature[fields, d[CR,DO]],
     CorrelatorSignature[fields, d[AN,UP], d[AN,DO]] ===
       CorrelatorSignature[fields, d[CR,DO], d[CR,UP]],
     With[{data = lehmannData[h0, levels, {{First[bog], conj[Last[bog]]},
         {d[AN,UP], d[CR,UP]}, {d[CR,DO], d[AN,DO]}, {d[AN,UP], d[AN,DO]}, {d[CR,DO], d[CR,UP]}}, 1/2]},
       {data[[1]], data[[2]] =!= {} && sameLehmannQ[data[[2]], data[[3]]],
        data[[4]] =!= {} && sameLehmannQ[data[[4]], data[[5]]]}]}],
  {{{True, False, True, False}, {True, False, True, False}, {False, False, False, False}},
   <||>, True, True, {{}, True, True}},
  TestID -> "Proximitized dot: charge and pair phase, Bogoliubov channels"]

VerificationTest[
  Module[{levels = {d[1], d[2], f[1], f[2]}, base, hj, ht, singlet, bonds, spins, m, data, mt,
    tunnel},
    base = AndersonZBW[d[1], f[1], 3, 1] + AndersonZBW[d[2], f[2], 3, 1];
    hj = base + 2 spinspin[d[1], d[2]];
    ht = base + hop[d[1], d[2]];
    singlet = nc[d[AN,1,DO], d[AN,2,UP]] - nc[d[AN,1,UP], d[AN,2,DO]];
    bonds = {hop[d[1], d[2]], current[d[1], d[2]], singlet + conj[singlet],
      I (singlet - conj[singlet])};
    spins = {spinz[d[1]] + spinz[d[2]], spinz[d[1]] - spinz[d[2]]};
    m = OperatorMultiplets[FindSymmetries[hj, levels], {d[1], d[2]}];
    data = lehmannData[hj, levels, Append[{#, #} & /@ Join[bonds, spins], spins], 1/2];
    mt = OperatorMultiplets[FindSymmetries[ht, levels], {d[1], d[2]}];
    tunnel = lehmannData[ht, levels, {#, #} & /@ bonds, 1/2];
    (* The uniform-staggered cross response vanishes by the discrete
       exchange of the impurities, not by the continuous group. *)
    {SameQ @@ (CorrelatorSignature[m, #] & /@ bonds),
     First[data] =!= {} && AllTrue[data[[2 ;; 4]], sameLehmannQ[First[data], #] &],
     sameLehmannQ[data[[5]], data[[6]]], CorrelatorSignature[m, First[spins], Last[spins]] =!= <||>,
     data[[7]], SameQ @@ (CorrelatorSignature[mt, #] & /@ Rest[bonds]),
     tunnel[[2]] =!= {} && AllTrue[tunnel[[3 ;;]], sameLehmannQ[tunnel[[2]], #] &],
     sameLehmannQ[tunnel[[1]], tunnel[[2]]]}],
  {True, True, False, True, {}, True, True, False},
  TestID -> "Two impurities: bond, current and nonlocal pairing; no uniform-staggered relation"]

VerificationTest[
  Module[{r = FindSymmetries[hop[d[], f[]], {d[], f[]}], m},
    m = OperatorMultiplets[r, {d[]}, "Subalgebra" -> True];
    {r["LieAlgebra"], OperatorMultiplets[r, {d[]}], m["LieAlgebra"],
     AllTrue[m["Generators"], ConservedQ[hop[d[], f[]], #] &], multipletSummary[m], weightsQ[m],
     multipletSummary[OperatorMultiplets[r, {d[], f[]}, 1]]}],
  {"u(1) + su(4)", $Failed, "su(2) + su(2)", True,
   {{-1, 4, 1, {1}}, {1, 3, 1, {2}}, {1, 3, 1, {2}}}, True, {{-1, 4, 1, {1}}, {-1, 4, 1, {1}}}},
  {OperatorMultiplets::mix},
  TestID -> "Dot-bath rotations: refuse, or keep the stabilizer of the dot"]

VerificationTest[
  Module[{h, m},
    h = number[d[], UP] + 2 number[d[], DO] + 3 nc[number[d[], UP], number[d[], DO]];
    m = OperatorMultiplets[FindSymmetries[h, {d[]}], {d[]}];
    {m["LieAlgebra"], Sort[Lookup[m["Multiplets"], {"Dimension", "Multiplicity"}]], weightsQ[m],
     unitaryQ[m], CorrelatorSignature[m, number[d[], UP], number[d[], DO]] =!= <||>,
     CorrelatorSignature[m, spinplus[d[]], spinplus[d[]]]}],
  {"u(1) + u(1)", Join[ConstantArray[{1,1}, 8], {{1,2}}], True, True, True, <||>},
  TestID -> "Abelian charges: one-dimensional multiplets and charge selection"]

VerificationTest[
  Module[{r = FindSymmetries[HubbardAtom[d[], 2], {d[]}], m},
    m = OperatorMultiplets[r, {d[]}];
    Quiet[{OperatorMultiplets[FindSymmetries[HubbardAtom[d[], 2], {d[]}, "Classify" -> False], {d[]}],
      OperatorMultiplets[r, {f[]}], OperatorMultiplets[r, {d[], d[]}], OperatorMultiplets[r, {d[]}, -1],
      OperatorMultiplets[r, {d[]}, "Parity" -> 2], OperatorMultiplets[r, {d[]}, "MaxWords" -> 3],
      OperatorMultiplets[FindSymmetries[KondoZBW[s[], {f[]}, {1}], {f[]}, "Spins" -> {s[]}], {f[]}],
      CorrelatorSignature[m, f[AN,UP]], CorrelatorSignature[m, nc[d[CR,UP], d[CR,DO], d[AN,DO]]],
      CorrelatorSignature[m, 0.5 spinz[d[]]], CorrelatorSignature[r, spinz[d[]]]}]],
  ConstantArray[$Failed, 11],
  TestID -> "Reject unclassified algebras, local moments, foreign levels and operators"]

VerificationTest[
  Module[{r = FindSymmetries[HubbardAtom[d[], 2], {d[]}]},
    {Lookup[OperatorMultiplets[r, {d[]}, 0], {"Words", "Multiplets"}],
     Lookup[OperatorMultiplets[r, {}], {"Support", "Multiplets"}],
     CorrelatorSignature[OperatorMultiplets[r, {d[]}], 1]}],
  {{{}, {}}, {{}, {}}, <||>},
  TestID -> "Empty operator spaces and the identity"]
