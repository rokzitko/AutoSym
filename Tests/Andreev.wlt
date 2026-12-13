leads = {f[-1], f[1]};
junction = Prepend[leads, d[]];
szTotal = Total[spinz /@ junction];
sxTotal = Total[spinx /@ junction];
etaRules = {d[t_,a_] :> -d[1-t,1-a], f[t_,l_,a_] :> f[1-t,-l,1-a]};
findAction[group_, elements_, rules_, anti_] := SelectFirst[elements,
  #["Antiunitary"] === anti && (group["Modes"] /. #["Rules"]) === (group["Modes"] /. rules) &];

VerificationTest[
  Module[{h, g, elements, ph, mirror, eta, r},
    h = AndreevPairZBW[d[], leads, 2, 1, 1/5, 1/3, 0, Pi/2];
    g = FindDiscreteSymmetries[h, junction];
    elements = DiscreteSymmetryElements[g];
    ph = findAction[g, elements, {d[t_,a_] :> -d[1-t,1-a], f[t_,l_,a_] :> f[1-t,l,1-a]}, True];
    mirror = findAction[g, elements, {f[t_,l_,a_] :> f[t,-l,a]}, True];
    eta = findAction[g, elements, etaRules, False];
    r = FindSymmetries[h, junction];
    {summary[r], conserved[h, r], ConservedQ[h, sxTotal], ConservedQ[h, szTotal],
     summary[FindSymmetries[h + hop @@ leads/15, junction]],
     AllTrue[{ph, mirror, eta}, AssociationQ],
     AllTrue[g["Modes"], SymmetryAction[SymmetryAction[#, mirror], ph] === SymmetryAction[#, eta] &],
     AllTrue[elements, Expand[SymmetryAction[h, #] - h] === 0 &]}],
  {{4, 2, "u(1) + su(2)"}, True, True, False, {1, 1, "u(1)"}, True, True, True},
  TestID -> "Pair qubit: hidden spin SU(2), Pi K, M K and their unitary product"]

(* Pair-qubit gauge, with spin-orbit links R -> d -> L. The spin-dependent
   sign printed in SciPost Phys. 20, 147 (2026), Eq. (9), fails for Eq. (1). *)
xRules = {d[t_,a_] :> d[1-t,a], f[t_,l_,a_] :> -I l (1-2 t) f[1-t,l,1-a]};
xPrinted = {d[t_,a_] :> d[1-t,a], f[t_,l_,a_] :> I l (1-2 a) (1-2 t) f[1-t,l,1-a]};
mirrorRules = {d[t_,a_] :> (2 a-1) d[t,a], f[t_,l_,a_] :> (2 a-1) f[t,-l,a]};
pairH = AndreevPairZBW[d[], leads, 2, 1, 1/5, 1/2, 2/5, phi];
pairPi = pairH /. phi -> Pi;
crossed = -I nc[f[CR,-1,UP], f[CR,1,UP]] + I nc[f[CR,-1,DO], f[CR,1,DO]];
pairQ = isospinx[d[]] - (crossed + conj[crossed])/2;

VerificationTest[
  Module[{g, elements, sym, derivative},
    g = FindDiscreteSymmetries[pairPi, junction];
    elements = DiscreteSymmetryElements[g];
    sym = findAction[g, elements, xRules, False];
    derivative = D[pairH, phi] /. phi -> Pi;
    {g["Order"], Length[elements], AllTrue[elements, Expand[SymmetryAction[pairPi, #] - pairPi] === 0 &],
     MissingQ[findAction[g, elements, xPrinted, False]], Expand[(pairPi /. xPrinted) - pairPi] =!= 0,
     AllTrue[g["Modes"], SymmetryAction[SymmetryAction[#, sym], sym] === # &],
     AllTrue[{number[d[]]-1, sxTotal, derivative, pairQ}, Expand[SymmetryAction[#, sym] + #] === 0 &],
     ConservedQ[pairH, pairQ], Expand[(pairH /. xRules) - pairH] =!= 0}],
  {32, 32, True, True, True, True, True, True, True},
  TestID -> "X at lambda=1/2, nu=1, phi=Pi: charge, spin, phase derivative and Q are odd"]

VerificationTest[
  Module[{g, elements, lift, xx, mk, mirror, anti, basis, blocks, switches, counts},
    g = FindDiscreteSymmetries[pairPi, junction];
    elements = DiscreteSymmetryElements[g];
    lift[rules_, anti_] := ManyBodySymmetry[g, findAction[g, elements, rules, anti]];
    xx = lift[xRules, False];
    mk = lift[{f[t_,l_,a_] :> f[t,-l,a]}, True];
    mirror = lift[mirrorRules, False];
    anti = SymmetryProduct[mk, xx];
    basis = DiscreteSymmetryBasis[xx];
    blocks = basis["Blocks"];
    switches[op_] := With[{pairs = SelectionRules[basis, op]},
      Length[pairs] == 4 && AllTrue[pairs, Function[t, With[
        {a = blocks[[t["Bra"]]], b = blocks[[t["Ket"]]]},
        a["Parity"] == b["Parity"] && a["Weight"] == -b["Weight"]]]]];
    counts = CommutantDimensions[pairPi, junction];
    {xx["SquareByParity"], SymmetryProduct[xx,mirror]["CommutationByParity"],
     Sort[anti["KramersParities"]], Sort[Length /@ Lookup[blocks, "Vectors"]],
     AllTrue[SelectionRules[basis, pairPi], #["Bra"] == #["Ket"] &],
     AllTrue[{number[d[]]-1, spinx[d[]], D[pairH, phi] /. phi -> Pi, anti, mirror}, switches],
     Lookup[counts, {"DistinctEnergies", "OddDimension", "ParityPaired"}]}],
  {<|1 -> -1, -1 -> -1|>, <|1 -> -1, -1 -> -1|>, {-1,1}, {16,16,16,16},
   True, True, {32,0,False}},
  TestID -> "Pair qubit: projective X, charge/spin/current selection and doublets within each parity"]

VerificationTest[
  Module[{g, elements, lift, xx, yy, basis, blocks, crossing},
    g = FindDiscreteSymmetries[pairPi, junction];
    elements = DiscreteSymmetryElements[g];
    lift[rules_] := ManyBodySymmetry[g, findAction[g, elements, rules, False]];
    xx = lift[xRules];
    yy = SymmetryProduct[xx, lift[mirrorRules]];
    basis = DiscreteSymmetryBasis[yy];
    blocks = SelectionRules[basis, pairH];
    (* X exchanges the two Y sectors and reflects phi about Pi. Within
       each sector all roots are simple. A root has zero slope iff it
       also zeros the phase derivative of the characteristic polynomial. *)
    crossing[block_] := Module[{m = block["Matrix"], m0, dm, e, t, p, p0, stationary, energy, flat},
      m0 = m /. phi -> Pi;
      dm = D[m,phi] /. phi -> Pi;
      p = CharacteristicPolynomial[m0 + t dm, e];
      p0 = p /. t -> 0;
      stationary = PolynomialGCD[p0, Coefficient[p,t]];
      energy = If[basis["Blocks"][[block["Bra"]]]["Parity"] == 1, 1, 0];
      flat = NullSpace[m0 - energy IdentityMatrix[Length[m0]]];
      {Exponent[PolynomialGCD[p0,D[p0,e]], e], Exponent[p0,e] - Exponent[stationary,e],
       (stationary /. e -> energy) === 0, Length[flat],
       Simplify[m . Transpose[flat] - energy Transpose[flat]] === ConstantArray[0, {16,1}]}];
    {yy["SquareByParity"], SymmetryProduct[xx,yy]["CommutationByParity"],
     Simplify[ExpToTrig[SymmetryAction[pairH,xx] - (pairH /. phi -> 2 Pi-phi)]] === 0,
     AllTrue[blocks, #["Bra"] == #["Ket"] &], crossing /@ blocks}],
  {<|1 -> 1, -1 -> 1|>, <|1 -> -1, -1 -> -1|>, True, True, ConstantArray[{0,15,True,1,True},4]},
  TestID -> "Pair qubit: 15 linear crossings at Pi and one phase-independent doublet per parity"]

VerificationTest[
  Module[{r, b, q, weights, even, transitions},
    r = FindSymmetries[pairPi, junction];
    b = SymmetryAdaptedBasis[r];
    q = SelectionRules[b, pairQ];
    weights = Association[Table[t["Bra"] -> t["Matrix"][[1,1]], {t, q}]];
    even = Select[Range[Length[b["Blocks"]]], b["Blocks"][[#]]["Parity"] == 1 &];
    transitions = SelectionRules[b, number[d[]]-1];
    {summary[r], AllTrue[q, #["Bra"] == #["Ket"] &&
       #["Matrix"] === weights[#["Bra"]] IdentityMatrix[Length[#["Matrix"]]] &],
     Sort[Tally[Flatten[Table[ConstantArray[weights[i], Length[b["Blocks"][[i]]["Vectors"]]], {i, even}]]]],
     Union[(Lookup[weights, #["Bra"], 0] - Lookup[weights, #["Ket"], 0]) & /@ transitions]}],
  {{2, 2, "u(1) + u(1)"}, True, {{-3/2,1},{-1/2,15},{1/2,15},{3/2,1}}, {-1,1}},
  TestID -> "Pair qubit: no even state at Q=0 and charge changes Q by one"]

spinQcharge = (bcs[d[]] - anhop @@ leads)/2;
spinH = AndreevSpinZBW[d[], leads, 2, 1, 1, wn, ws, phi];

VerificationTest[
  Module[{h = spinH /. wn -> 0, r, modes, comm},
    r = FindSymmetries[h, junction];
    modes = r["Modes"];
    comm[q_, op_] := Expand[komutator[q, op]];
    {summary[r], conserved[h, r], ConservedQ[h, spinQcharge], ConservedQ[h, szTotal],
     ConservedQ[spinH, spinQcharge], ConservedQ[h + (number[d[]]-1)/7, spinQcharge],
     summary[FindSymmetries[spinH, junction]], ConservedQ[spinQcharge, szTotal],
     (* On a single field exp(i Pi ad_Q) = 2 i ad_Q, likewise for Sz. *)
     AllTrue[{spinQcharge, szTotal}, Function[q,
       AllTrue[modes, comm[q, comm[q, #]] === #/4 &]]],
     AllTrue[modes, -4 comm[szTotal, comm[spinQcharge, #]] === (# /. etaRules) &]}],
  {{2, 2, "u(1) + u(1)"}, True, True, True, False, False, {1, 1, "u(1)"}, True, True, True},
  TestID -> "Spin qubit: arbitrary phase, pure W_S, eta generated by Q+Sz, breaking by W_N or detuning"]

VerificationTest[
  Module[{h, g, eta, plus, gauge, derivative},
    h = spinH /. {wn -> 0, ws -> 1/5, phi -> Pi/2};
    g = FindDiscreteSymmetries[h, junction];
    eta = findAction[g, DiscreteSymmetryElements[g], etaRules, False];
    plus = Total[spinplus /@ junction];
    gauge = {d[t_,a_] :> I (1-2 t) d[t,a], f[t_,1,a_] :> -f[t,1,a]};
    derivative = D[spinH, phi] /. wn -> 0;
    {summary[FindSymmetries[h, junction]],
     Expand[SymmetryAction[spinH, eta] - (spinH /. wn -> -wn)] === 0,
     AllTrue[{derivative, szTotal}, Expand[SymmetryAction[#, eta] - #] === 0 &],
     AllTrue[{number[d[]]-1, plus}, Expand[SymmetryAction[#, eta] + #] === 0 &],
     Expand[ExpToTrig[(spinH /. gauge) - (spinH /. phi -> phi+2 Pi)]] === 0}],
  {{2, 2, "u(1) + u(1)"}, True, True, True, True},
  TestID -> "Spin qubit: eta selection rules, parameter reflection and 2 Pi gauge equivalence"]

VerificationTest[
  Module[{energies = {-1,1}, bath, contact, direct, q, up, down},
    bath = Sum[k x (number[f[l,k]]-1) - bcs[f[l,k]], {k,energies}, {l,energies}];
    contact = Sum[genhop[Exp[I l phi/4]/2, f[l,k], d[]], {k,energies}, {l,energies}];
    direct = Sum[matrixhop[I ws Exp[-I phi/2] PauliZ/2, f[-1,k], f[1,p]], {k,energies}, {p,energies}];
    q = isospinx[d[]] - Sum[anhop[f[-1,k], f[1,-k]], {k,energies}]/2;
    (* u and v here denote the two coherence factors, interchanged at -x. *)
    up[a_] := u f[AN,-1,1,UP] - v f[CR,-1,1,DO] + a (v f[AN,1,-1,UP] - u f[CR,1,-1,DO]);
    down[a_] := u f[AN,-1,1,DO] + v f[CR,-1,1,UP] + a (v f[AN,1,-1,DO] + u f[CR,1,-1,UP]);
    {AllTrue[{isozsq[d[]], bath, contact, direct}, ConservedQ[#, q] &],
     And @@ Flatten[Table[Expand[komutator[q, qp[a]] + a qp[a]/2] === 0,
       {qp, {up, down}}, {a, {-1,1}}]]}],
  {True, True}, TestID -> "Spin qubit beyond ZBW: reflected energy pairs and QP channel charges"]

VerificationTest[
  Module[{dark, h, field, tuned},
    (* Lead combination orthogonal to the hybridization at phi=Pi. *)
    dark[a_] := ((1+I) f[AN,-1,a] - (1-I) f[AN,1,a])/2;
    h = Expand[ExpToTrig[AndreevSpinZBW[d[], leads, u, gap, v, 0, ws, Pi, 1+x]]];
    Table[field = (dark[UP] - sign conj[dark[DO]])/Sqrt[2];
      tuned = h /. ws -> sign gap;
      {Expand[nc[conj[field], field] + nc[field, conj[field]]], Expand[nc[field, field]],
       ConservedQ[tuned, field], ConservedQ[tuned, nc[conj[field], field]],
       Expand[komutator[h, field]] =!= 0}, {sign, {-1,1}}]],
  ConstantArray[{1, 0, True, True, True}, 2],
  TestID -> "Spin qubit ZBW zero mode at W_S=+/-gap, including arbitrary detuning"]

VerificationTest[
  Module[{h, r, counts},
    Table[
      h = AndreevSpinZBW[d[], leads, 3, 2, 1, 0, w, Pi, 7/6];
      r = FindConservedOperators[h, junction, 1, "Parity" -> -1];
      counts = CommutantDimensions[h, junction];
      {r["Dimension"], AllTrue[r["Operators"], ConservedQ[h, #] &],
       counts["OddDimension"], counts["ParityPaired"]}, {w, {1,2,-2}}]],
  {{0,True,0,False}, {2,True,128,True}, {2,True,128,True}},
  TestID -> "Spin qubit: discover both linear Majoranas and check complete parity pairing"]

VerificationTest[
  Module[{dark, h, field, r, w, op, check},
    dark[a_] := (Exp[I phi/4] f[AN,-1,a] - Exp[-I phi/4] f[AN,1,a])/Sqrt[2];
    check[sign_] := Module[{mode = f[AN,-1,UP]},
      h = AndreevSpinZBW[d[], leads, u, gap, v, 0, sign gap Sin[phi/2], phi, 1+x];
      field = (dark[UP] - sign conj[dark[DO]])/Sqrt[2];
      w = -sign gap Cos[phi/2];
      r = FindEigenoperators[h, junction, 1];
      op = r["Operators"][[First[FirstPosition[r["Frequencies"], w, Missing[], {1}]]]];
      {Sort[r["Frequencies"]] == Sort[{w,-w}], FreeQ[op, _d],
       Simplify[ExpToTrig[Expand[op Coefficient[field,mode] - field Coefficient[op,mode]]]] === 0,
       Simplify[ExpToTrig[Expand[komutator[h,field] - w field]]] === 0}];
    check /@ {-1,1}],
  ConstantArray[True, {2,4}],
  TestID -> "Spin qubit ZBW: discover the exact finite-phase fermion and its signed frequency"]

VerificationTest[
  Module[{energies = {-1,1}, levels, h, sz, check},
    (* Two equal-weight levels in each lead. At phi=Pi/3 and Delta=2,
       g=Delta sin(phi/2)=1, so |W_S|=2 rather than the ZBW value g. *)
    levels = Prepend[Flatten[Table[f[l,k], {l,energies}, {k,energies}]], d[]];
    sz = Total[spinz /@ levels];
    h = HubbardAtom[d[],u,x] +
      Sum[k (number[f[l,k]]-1) - 2 bcs[f[l,k]] + genhop[v Exp[I l Pi/12]/2, f[l,k], d[]],
        {k,energies}, {l,energies}] +
      Sum[matrixhop[I ws Exp[-I Pi/6] PauliZ/2, f[-1,k], f[1,p]], {k,energies}, {p,energies}];
    h = Expand[ExpToTrig[h]];
    check[sign_] := Module[{hh = h /. ws -> 2 sign, r, j, chi, row},
      r = FindEigenoperators[hh, levels, 1];
      j = First[FirstPosition[r["Frequencies"], -sign Sqrt[3], Missing[], {1}]];
      row = r["Coefficients"][[j]];
      chi = r["Operators"][[j]]/Sqrt[Simplify[row . Conjugate[row]]];
      {Sort[r["Frequencies"]] == {-Sqrt[3],Sqrt[3]}, FreeQ[chi, _d],
       Simplify[Expand[komutator[hh,chi] + sign Sqrt[3] chi]] === 0,
       Simplify[Expand[komutator[sz,chi] + chi/2]] === 0,
       Simplify[Expand[nc[chi,chi]]] === 0,
       Simplify[Expand[nc[conj[chi],chi] + nc[chi,conj[chi]]]] === 1,
       AllTrue[{d[AN,UP],d[AN,DO]}, ConservedQ[nc[conj[chi],chi], #] &]}];
    {FindEigenoperators[h /. ws -> 1, levels, 1]["Dimension"], check[1], check[-1]}],
  {0, ConstantArray[True,7], ConstantArray[True,7]},
  TestID -> "Dispersive Andreev junction: dark fermion at finite energy for both SOC signs and arbitrary U, x, V"]
