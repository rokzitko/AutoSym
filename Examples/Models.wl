(* Explicit SNEG Hamiltonians used in the regression suite. All level
   arguments are templates such as d[] or f[1]. Parameters are real. *)
BeginPackage["AutoSymModels`", {"Sneg`"}];
HubbardAtom::usage = "HubbardAtom[d, U, x] uses x = epsilon_d + U/2.";
AndersonZBW::usage = "AndersonZBW[d, f, U, V, x, gap] couples the dot to one level with real gap.";
HundZBW::usage = "HundZBW[{d1,d2}, {f1,f2}, U, J, V, {x1,x2}] uses -J S1.S2.";
ThreeOrbitalZBW::usage = "ThreeOrbitalZBW[dots, bath, U, J, V, alpha, x] uses alpha=1 for Kanamori, 0 for Dworin-Narath.";
KondoZBW::usage = "KondoZBW[s, bath, exchanges] couples a local SNEG spin to the channels.";
SU4ZBW::usage = "SU4ZBW[dots, bath, U, V, x] is the two-orbital flavor-symmetric model.";
AndreevPairZBW::usage = "AndreevPairZBW[d, {l,r}, U, gap, V, lambda, tau, phi, nu] uses the pair-qubit gauge.";
AndreevSpinZBW::usage = "AndreevSpinZBW[d, {l,r}, U, gap, V, wn, ws, phi, nu] uses the real-gap spin-qubit gauge.";

Begin["`Private`"];

HubbardAtom[d_, u_, x_:0] := u/2 isozsq[d] + x (number[d]-1);
AndersonZBW[d_, f_, u_, v_, x_:0, gap_:0] :=
  HubbardAtom[d, u, x] + v hop[d, f] - gap bcs[f];

HundZBW[dots_, bath_, u_, j_, v_] := HundZBW[dots, bath, u, j, v, {0,0}];
HundZBW[{d1_,d2_}, {f1_,f2_}, u_, j_, v_, {x_,y_}] :=
  HubbardAtom[d1, u, x] + HubbardAtom[d2, u, y] - j spinspin[d1, d2] +
    v (hop[d1, f1] + hop[d2, f2]);

SU4ZBW[dots:{_,_}, bath:{_,_}, u_, v_, x_:0] := With[{q = Total[number[dots]]-2},
  u/2 pow[q, 2] + x q + v Total[hop[dots, bath]]];

(* Horvat, Zitko, Mravlje, PRB 94, 165140 (2016), Eq. (5).
   Real Cartesian orbitals: L_x = -i sum_sigma (d_y^dag d_z - h.c.).
   The one-body term is absorbed in x = epsilon_0 + 5 (U-3J)/2. *)
ThreeOrbitalZBW[dots:{a_,b_,c_}, bath:{_,_,_}, u_, j_, v_, alpha_, x_:0] :=
  Module[{q = Total[number[dots]]-3, l2},
    l2 = Total[pow[#, 2] & /@ {current[b,c], current[c,a], current[a,b]}];
    (u-3 j)/2 pow[q, 2] + x q - 2 j Last[manyspin[dots]] - alpha j/2 l2 +
      v Total[hop[dots, bath]]
  ];

KondoZBW[s_[i___], bath_List, exchanges_List] /; Length[bath] == Length[exchanges] :=
  Sum[exchanges[[l]] nc[s[i,a], spinxyz[bath[[l]]][[a]]], {l, Length[bath]}, {a,3}];

(* Ilicin and Zitko, SciPost Phys. 20, 147 (2026), Eq. (1). Both
   spin-orbit links point in the same direction along the path. *)
AndreevPairZBW[d_, {l_,r_}, u_, gap_, v_, lambda_, tau_, phi_, nu_:1] :=
  With[{t = v ((1-lambda) IdentityMatrix[2] + I lambda PauliX)},
    u/2 pow[number[d]-nu, 2] - gap (bcs[l,-phi/2] + bcs[r,phi/2]) +
      matrixhop[t, l, d] + matrixhop[t, d, r] + tau v hop[l,r]];

(* Ilicin and Zitko, arXiv:2610.08557, Eqs. (3)-(12). V is the total
   dot hopping in quadrature; the SOC axis is z, on the direct link. *)
AndreevSpinZBW[d_, {l_,r_}, u_, gap_, v_, wn_, ws_, phi_, nu_:1] :=
  u/2 pow[number[d]-nu, 2] - gap (bcs[l] + bcs[r]) +
    genhop[v Exp[-I phi/4]/Sqrt[2], l, d] + genhop[v Exp[I phi/4]/Sqrt[2], r, d] +
    matrixhop[Exp[-I phi/2] (wn IdentityMatrix[2] + I ws PauliZ), l, r];

End[];
EndPackage[];
