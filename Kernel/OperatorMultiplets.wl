OperatorMultiplets::input = "Provide a classified, purely fermionic FindSymmetries result with numerical Cartan generators and distinct support levels from its \"Levels\".";
OperatorMultiplets::mix = "The symmetry generators rotate the support into `1`. Include these levels, or use \"Subalgebra\" -> True to keep only the generators that preserve the support.";
OperatorMultiplets::roots = "The root data, a highest-weight dimension or an exact check of the operator multiplets failed.";
OperatorMultiplets::diag = "The exact eigenspaces of a Cartan generator acting on operators could not be resolved.";
OperatorMultiplets::degree = FindConservedOperators::degree;
OperatorMultiplets::limit = FindConservedOperators::limit;
CorrelatorSignature::op = "Supply an OperatorMultiplets result and exact SNEG operators that are linear combinations of its \"Words\" and the identity.";

badMultiplets[] := (Message[OperatorMultiplets::roots]; Throw[$Failed, invalid]);

(* Positions of the modes of the given levels in the full mode order. *)
levelModes[data_, levels_] := Block[{BASIS},
  Flatten[Position[data["Modes"], Alternatives @@ (conj /@ makebasis[levels]), {1}]]];

supportAxes[data_, support_] := Module[{modes = levelModes[data, support]},
  If[Length[modes] != Length[Block[{BASIS}, makebasis[support]]],
    Message[OperatorMultiplets::input]; Throw[$Failed, invalid]];
  Sort[Join[2 modes-1, 2 modes]]
];

(* A plane joining a support axis to any other axis moves every support
   word out of the support, whatever its degree. The generators without
   such planes form the stabilizer, which must be classified anew. *)
supportAlgebra[result_, data_, axes_, restrict_] := Module[
  {v = result["Coefficients"], planes = result["Planes"], mix, used, others, sub},
  mix = Flatten[Position[planes, {a_, b_} /; Xor[MemberQ[axes, a], MemberQ[axes, b]], {1}]];
  used = If[v === {} || mix === {}, {},
    Pick[mix, (!AllTrue[#, zeroQ] &) /@ Transpose[v[[All, mix]]]]];
  If[used === {}, Return[result]];
  If[!TrueQ[restrict],
    others = Complement[Ceiling[Flatten[planes[[used]]]/2], Ceiling[axes/2]];
    Message[OperatorMultiplets::mix,
      Select[data["Levels"], IntersectingQ[levelModes[data, {#}], others] &]];
    Throw[$Failed, invalid]];
  sub = NullSpace[Transpose[v[[All, mix]]]];
  sub = If[sub === {}, {}, RowReduce[sub . v]];
  sub = Join[<|"Dimension" -> Length[sub], "Coefficients" -> sub,
    "Generators" -> operators[sub, data]|>, lieData[sub, data]];
  If[!FreeQ[sub["LieAlgebra"], _Missing], badMultiplets[]];
  sub
];

(* wordMatrix maps the coefficients of O to those of -i[G,O]; ad_G = [G,.]
   is i times its square block. Rows beyond that block leave the space. *)
adjointMatrix[terms_, words_] := Module[{m = wordMatrix[terms, words, True], n = Length[words]},
  If[Length[m] > n && !AllTrue[m[[n+1 ;;]]["NonzeroValues"], zeroQ], badMultiplets[]];
  I m[[;; n]]
];

planeTerms[row_, planes_] := With[{ids = Flatten[Position[row, x_ /; !zeroQ[x], {1}, Heads -> False]]},
  AssociationThread[planes[[ids]] -> row[[ids]]]];

(* Weights are eigenvalues of [C,.], hence differences of state weights,
   in the same coordinates as the roots. Within one degree all words have
   the same trace norm, so ad is Hermitian for the Euclidean product. *)
degreeSpace[k_, axes_, algebra_, data_] := Module[
  {words = Subsets[axes, {k}], cartan, generators, blocks},
  cartan = adjointMatrix[majoranaTerms[#, data], words] & /@ algebra["CartanGenerators"];
  If[!AllTrue[Flatten[#["NonzeroValues"] & /@ cartan], NumericQ],
    Message[OperatorMultiplets::input]; Throw[$Failed, invalid]];
  generators = adjointMatrix[planeTerms[#, data["Planes"]], words] & /@ algebra["Coefficients"];
  blocks = {weightBlock[(-1)^k, {}, IdentityMatrix[Length[words]]]};
  Do[blocks = Flatten[splitWeight[#, Normal[c], OperatorMultiplets] & /@ blocks, 1], {c, cartan}];
  <|"Degree" -> k, "Words" -> words, "Blocks" -> blocks, "Generators" -> generators,
    "Highest" -> weightMultiplets[algebra, blocks, generators, Length[words], OperatorMultiplets]|>
];

pathVectors[generators_, v_, paths_] :=
  (Expand[Fold[Function[{x, g}, Normal[generators[[g]] . x]], v, #]] &) /@ paths;

(* Breadth-first products of generators applied to a highest vector,
   kept while they enlarge the span, until the Weyl dimension. The span
   is tracked by incremental elimination with unit pivots. *)
generatorPaths[v_, generators_, dim_] := Module[
  {paths = {{}}, vectors = {v}, basis = {}, pivots = {}, independent, i = 1, w},
  independent[x_] := Module[{y = x, p},
    Do[y = Expand[y - y[[pivots[[k]]]] basis[[k]]], {k, Length[basis]}];
    p = FirstPosition[y, e_ /; !zeroQ[e], Missing[], {1}, Heads -> False];
    If[MissingQ[p], False,
      AppendTo[basis, Expand[y/y[[First[p]]]]]; AppendTo[pivots, First[p]]; True]];
  independent[v];
  While[i <= Length[vectors] && Length[vectors] < dim,
    Do[
      w = Expand[Normal[generators[[g]] . vectors[[i]]]];
      If[independent[w], AppendTo[vectors, w]; AppendTo[paths, Append[paths[[i]], g]]];
      If[Length[vectors] == dim, Break[]],
      {g, Length[generators]}];
    i++];
  If[Length[vectors] != dim, badMultiplets[]];
  paths
];

sameWeightQ[w1_, w2_] := Length[w1] == Length[w2] && AllTrue[w1 - w2, zeroQ];

(* Highest vectors of equal weight and parity span equivalent irreps, also
   in different degrees. The paths define intertwiners phi_a with
   phi_a(P v_1) = P v_a for every product P of generators. They commute
   with the weight projections, so the same Gram-Schmidt coefficients
   applied to every copy give orthonormal bases related by phi_a. *)
operatorMultiplet[group_, spaces_, height_] := Module[
  {ref = First[group], dim, scale, paths, path, project, steps, keys, weights, rows, rep, first},
  dim = ref[[2]]["Dimension"];
  (* Work with highest vectors divided by their first nonzero entry s_a,
     which usually removes the normalization radicals. Then phi_a maps the
     reference paths to s_1/s_a times those of copy a; restore s_a/s_1. *)
  scale[v_] := SelectFirst[v, !zeroQ[#] &];
  paths = generatorPaths[ref[[3]]/scale[ref[[3]]], spaces[[ref[[1]]]]["Generators"], dim];
  path[{s_, _, v_}] := pathVectors[spaces[[s]]["Generators"], v/scale[v], paths];
  project[s_, k_, w_] := With[
    {b = SelectFirst[spaces[[s]]["Blocks"], sameWeightQ[#["Weight"], w] &]},
    If[MissingQ[b], badMultiplets[]];
    Expand[k . ConjugateTranspose[b["Vectors"]] . b["Vectors"]]];
  (* Independent projected paths of the reference copy and their
     Gram-Schmidt coefficients, one entry per weight of the irrep. *)
  steps = With[{k = path[ref]}, Flatten[Last[Reap[Do[
    With[{p = project[ref[[1]], k, b["Weight"]]},
      If[!AllTrue[Flatten[p], zeroQ],
        With[{idx = pivotColumns[Transpose[p]]}, With[{x = p[[idx]]},
          Sow[{b["Weight"], idx, Simplify[Orthogonalize[x] .
            ConjugateTranspose[x] . Inverse[x . ConjugateTranspose[x]]]}]]]]],
    {b, spaces[[ref[[1]]]]["Blocks"]}]]], 1]];
  (* Highest weight first; equal heights keep the block order. *)
  keys = Round[10^10 (height[First[#]] & /@ steps)];
  steps = steps[[Ordering[Transpose[{-keys, Range[Length[steps]]}]]]];
  weights = Flatten[ConstantArray[#[[1]], Length[#[[2]]]] & /@ steps, 1];
  If[Length[weights] != dim, badMultiplets[]];
  rows = Table[With[{k = path[c]},
      Simplify[scale[c[[3]]]/scale[ref[[3]]] Join @@
        (#[[3]] . project[c[[1]], k, #[[1]]][[#[[2]]]] & /@ steps)]],
    {c, group}];
  (* Orthonormal copies with identical generator matrices. *)
  rep[a_] := Expand[Normal[Conjugate[rows[[a]]] . # . Transpose[rows[[a]]]]] & /@
    spaces[[group[[a,1]]]]["Generators"];
  first = rep[1];
  Do[
    If[!AllTrue[Flatten[rows[[a]] . ConjugateTranspose[rows[[a]]] - IdentityMatrix[dim]], zeroQ] ||
       !AllTrue[Flatten[rep[a] - first], zeroQ], badMultiplets[]],
    {a, Length[group]}];
  <|"Record" -> ref[[2]], "Copies" -> group[[All, 1]], "Weights" -> weights, "Rows" -> rows|>
];

Options[OperatorMultiplets] = {"Parity" -> All, "MaxWords" -> 1024, "Subalgebra" -> False};
OperatorMultiplets[result_Association, support_List, opts:OptionsPattern[]] :=
  OperatorMultiplets[result, support, 2, opts];
OperatorMultiplets[result_Association, support_List, degree:Except[_Rule | _RuleDelayed],
  OptionsPattern[]] := Catch[Module[
  {parity = OptionValue["Parity"], levels, data, axes, orders, count, algebra, spaces,
   offsets, words, copies, groups, positive, rho, height, multiplets, embed},
  levels = asLevel /@ support;
  If[!KeyExistsQ[result, "CartanGenerators"] || Lookup[result, "Spins", {}] =!= {} ||
     !FreeQ[result["LieAlgebra"], _Missing] || !DuplicateFreeQ[levels] ||
     !SubsetQ[result["Levels"], levels],
    Message[OperatorMultiplets::input]; Return[$Failed]];
  If[!(degree === All || (IntegerQ[degree] && degree >= 0)) || !MemberQ[{1,-1,All}, parity],
    Message[OperatorMultiplets::degree, degree, parity]; Return[$Failed]];
  data = modeData[result["Levels"], {}];
  axes = supportAxes[data, levels];
  orders = Select[Range[If[degree === All, Length[axes], Min[degree, Length[axes]]]],
    parity === All || (-1)^# == parity &];
  count = Total[Binomial[Length[axes], orders]];
  If[!TrueQ[count <= OptionValue["MaxWords"]],
    Message[OperatorMultiplets::limit, count, OptionValue["MaxWords"]]; Return[$Failed]];
  algebra = supportAlgebra[result, data, axes, OptionValue["Subalgebra"]];
  spaces = degreeSpace[#, axes, algebra, data] & /@ orders;
  words = Join @@ Lookup[spaces, "Words", {}];
  offsets = Most[Accumulate[Prepend[Length /@ Lookup[spaces, "Words", {}], 0]]];
  copies = Flatten[Table[{s, r, v}, {s, Length[spaces]}, {r, spaces[[s]]["Highest"]},
    {v, r["Vectors"]}], 2];
  groups = GatherBy[copies, {#[[2]]["Parity"], RootReduce /@ #[[2]]["HighestWeight"]} &];
  positive = Lookup[algebra, "PositiveRoots", {}];
  rho = Total[positive]/2;
  height[w_] := If[positive === {}, 0, (algebra["CartanNormalization"] . N[w, 50]) . rho];
  embed[s_, v_] := Join[ConstantArray[0, offsets[[s]]], v,
    ConstantArray[0, count - offsets[[s]] - Length[v]]];
  multiplets = Table[
    With[{m = operatorMultiplet[g, spaces, height]},
      <|KeyDrop[m["Record"], "Vectors"], "Multiplicity" -> Length[g],
        "Degrees" -> Lookup[spaces[[m["Copies"]]], "Degree"], "Weights" -> m["Weights"],
        "Coefficients" -> Transpose[MapThread[Function[{s, r}, embed[s, #] & /@ r],
          {m["Copies"], m["Rows"]}]],
        "Operators" -> Transpose[MapThread[Function[{s, r},
          wordOperators[r, spaces[[s]]["Words"], data["Modes"]]], {m["Copies"], m["Rows"]}]]|>],
    {g, groups}];
  <|"Levels" -> result["Levels"], "Modes" -> data["Modes"], "Support" -> levels,
    "LieAlgebra" -> algebra["LieAlgebra"], "Generators" -> algebra["Generators"],
    "CartanGenerators" -> algebra["CartanGenerators"], "Words" -> words,
    "Multiplets" -> multiplets|>
 ], invalid];

badOperator[] := (Message[CorrelatorSignature::op]; Throw[$Failed, invalid]);

(* Coefficients in the ordered Hermitian words; odd and non-Hermitian
   operators are allowed. The identity component is dropped. *)
wordVector[m_, op_] := Module[{a = m["Modes"], fields, rules, expr, terms, index, vec, factors,
   scalar, ops, ids},
  If[!FreeQ[op, _?InexactNumberQ], badOperator[]];
  fields = Table[(gamma[2 i-1] + I gamma[2 i])/Sqrt[2], {i, Length[a]}];
  rules = Thread[Join[a, conj /@ a] -> Join[fields, conj /@ fields]];
  expr = Expand[op /. rules];
  terms = Which[expr === 0, {}, Head[expr] === Plus, List @@ expr, True, {expr}];
  index = AssociationThread[m["Words"] -> Range[Length[m["Words"]]]];
  vec = ConstantArray[0, Length[m["Words"]]];
  Do[
    factors = If[Head[t] === Times, List @@ t, {t}];
    scalar = Times @@ Select[factors, isnumericQ];
    ops = Select[factors, !TrueQ[isnumericQ[#]] &];
    ids = Which[ops === {}, {}, Length[ops] == 1 && Head[First[ops]] === nc, List @@ First[ops],
      Length[ops] == 1, ops, True, badOperator[]];
    If[!MatchQ[ids, {gamma[_Integer] ...}], badOperator[]];
    ids = First /@ ids;
    If[!OrderedQ[ids] || !DuplicateFreeQ[ids], badOperator[]];
    If[ids =!= {},
      If[!KeyExistsQ[index, ids], badOperator[]];
      vec[[index[ids]]] += (-I)^Quotient[Length[ids], 2] scalar],
    {t, terms}];
  vec
];

(* For any F(X,Y) = <<X; Y^dag>> invariant under the group, Schur's lemma
   gives F(E_pa, E_qb) = delta_pq M_ab on aligned orthonormal components,
   so <<A;B>> = sum over multiplets of Tr(S M^T) with S below. *)
CorrelatorSignature[m_Association, a_] := CorrelatorSignature[m, a, conj[a]];
CorrelatorSignature[m_Association, a_, b_] := Catch[Module[{x, y, alpha, beta, s},
  If[!KeyExistsQ[m, "Multiplets"] || !KeyExistsQ[m, "Words"], badOperator[]];
  x = wordVector[m, a];
  y = wordVector[m, conj[b]];
  Association[Flatten[Last[Reap[Do[
    With[{e = m["Multiplets"][[i]]["Coefficients"]},
      alpha = Conjugate[e] . x;
      beta = Conjugate[e] . y;
      s = Simplify[Transpose[alpha] . Conjugate[beta]];
      If[!AllTrue[Flatten[s], zeroQ], Sow[i -> s]]],
    {i, Length[m["Multiplets"]]}]]], 1]]
 ], invalid];
