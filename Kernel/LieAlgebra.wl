(* The traceless Hermitian generators obey [G_i,G_j] = i f_ij^k G_k.
   The same f are obtained from ordinary commutators of real skew matrices.
   Since the stabilizer is closed, independent pivot columns suffice. *)
pivotColumns[m_] := Map[First[FirstPosition[#, Except[0], Missing[], {1}, Heads -> False]] &,
  Select[RowReduce[m], !AllTrue[#, # === 0 &] &]];

structureConstants[v_, planes_] := Module[{piv, n, mats, slices, m, comm},
  piv = pivotColumns[v];
  n = Max[planes];
  mats = Table[
    m = SparseArray[Thread[planes -> row], {n,n}];
    Normal[m - Transpose[m]], {row, v}];
  slices = Table[
    comm = mats[[All, pair[[2]]]] . Transpose[mats[[All, pair[[1]]]]];
    comm - Transpose[comm], {pair, planes[[piv]]}];
  Map[Together, Transpose[slices, {3,1,2}] . Inverse[v[[All, piv]]], {3}]
];

(* Intersect centralizers until the remaining subalgebra is Abelian.
   Start with the conserved diagonal charges to favor occupation weights. *)
cartanSubalgebra[v_, planes_, f_] := Module[
  {d = Length[v], off, commuting, rest, centralize, next},
  off = Flatten[Position[planes, {a_, b_} /; !(OddQ[a] && b == a+1), {1}]];
  commuting = If[off === {}, IdentityMatrix[d], NullSpace[Transpose[v[[All, off]]]]];
  rest = IdentityMatrix[d];
  centralize[x_] := NullSpace[Transpose[rest . (x . f)]] . rest;
  Do[rest = centralize[x], {x, commuting}];
  While[True,
    next = SelectFirst[rest, !AllTrue[Flatten[rest . (# . f)], zeroQ] &];
    If[MissingQ[next], Break[]];
    rest = centralize[next]];
  rest
];

(* Classify one connected component. In particular B_r and C_r have the
   same dimension and rank, but a different number of short simple roots. *)
factorData[indices_, simple_, positive_, tol_] := Module[
  {s = simple[[indices]], r, count, lens, short, family, name},
  r = Length[s];
  count = Count[positive, x_ /; Max[Abs[s . x]] > tol];
  lens = Norm /@ s;
  short = Count[lens, x_ /; x < Max[lens]-tol];
  {family, name} = Which[
    short == 0 && count == r (r+1)/2, {"A", "su(" <> ToString[r+1] <> ")"},
    short == 0 && r >= 4 && count == r (r-1), {"D", "so(" <> ToString[2 r] <> ")"},
    short == 0 && MemberQ[{{6,36},{7,63},{8,120}}, {r,count}], {"E", "e" <> ToString[r]},
    short == r-1 && count == r^2, {"C", "usp(" <> ToString[2 r] <> ")"},
    short == 1 && count == r^2, {"B", "so(" <> ToString[2 r+1] <> ")"},
    r == 2 && count == 6, {"G", "g2"},
    r == 4 && count == 24, {"F", "f4"},
    True, Throw[$Failed, rootsFailed]];
  <|"Type" -> family <> ToString[r], "Algebra" -> name, "Rank" -> r,
    "Dimension" -> r+2 count, "RootIndices" -> indices|>
];

(* Only root identification uses numerical linear algebra. Use the positive
   invariant metric induced by the Majorana representation, including local
   spin blocks. A regular Cartan element resolves all root spaces at once. *)
rootData[v_, f_, c_, centerDim_] := Catch[Module[
  {d = Length[f], rank = Length[c], prec = 50, tol = 10^-15, g, r, change,
   adj, dir, vals, vecs, regular, positive, vectors, sums, simple, cartan, cm, parts, factors},
  If[rank == d, Return[<|"SimpleFactors" -> {}, "CartanMatrix" -> {}|>]];
  If[!MatrixQ[v, NumericQ], Throw[$Failed, rootsFailed]];
  g = N[v . Transpose[v], prec];
  r = CholeskyDecomposition[g];
  change = Inverse[Transpose[CholeskyDecomposition[N[c, prec] . g . Transpose[N[c, prec]]]]];
  adj = With[{fn = N[f, prec], inv = Inverse[r]},
    Table[I r . Transpose[x . fn] . inv, {x, change . c}]];
  If[!TrueQ[Max[Abs[adj - (ConjugateTranspose /@ adj)]] < tol], Throw[$Failed, rootsFailed]];
  adj = ((# + ConjugateTranspose[#])/2 &) /@ adj;
  Do[
    dir = N[Sqrt[Prime[Range[rank] + attempt rank]], prec];
    (* Shift the exact zero modes away from the origin during numerical
       diagonalization; the Cartan subalgebra gives rank such modes. *)
    {vals, vecs} = Eigensystem[dir . adj + IdentityMatrix[d]];
    vals = vals - 1;
    regular = Count[vals, x_ /; Abs[x] < tol] == rank &&
      Min[Abs[Differences[Sort[Select[Re[vals], # > tol &]]]]] > tol;
    If[TrueQ[regular], Break[]],
    {attempt, 0, 3}];
  If[!TrueQ[regular], Throw[$Failed, rootsFailed]];
  vectors = Pick[vecs, (# > tol & /@ Re[vals])];
  If[2 Length[vectors] + rank != d, Throw[$Failed, rootsFailed]];
  positive = Table[Re[Conjugate[u] . mat . u], {u, vectors}, {mat, adj}];
  If[Max[Abs[Flatten[Table[adj[[j]] . vectors[[i]] - positive[[i,j]] vectors[[i]],
      {i, Length[vectors]}, {j, rank}]]]] > tol, Throw[$Failed, rootsFailed]];
  sums = Flatten[Outer[Plus, positive, positive, 1], 1];
  simple = Select[positive, Function[x, AllTrue[sums, Norm[x-#] > tol &]]];
  If[Length[simple] != rank-centerDim, Throw[$Failed, rootsFailed]];
  cartan = Table[2 (x . y)/(x . x), {x, simple}, {y, simple}];
  cm = Round[cartan];
  If[Max[Abs[cartan-cm]] > tol || Min[Flatten[cm]] < -3 ||
     Max[cm - 2 IdentityMatrix[Length[cm]]] > 0 || Det[cm] <= 0, Throw[$Failed, rootsFailed]];
  parts = ConnectedComponents[AdjacencyGraph[Abs[Sign[cm]] - IdentityMatrix[Length[cm]]]];
  factors = SortBy[factorData[Sort[#], simple, positive, tol] & /@ parts, #["Type"] &];
  If[Total[Lookup[factors, "Dimension"]] + centerDim != d, Throw[$Failed, rootsFailed]];
  <|"SimpleFactors" -> factors, "CartanMatrix" -> cm, "CartanNormalization" -> change,
    "PositiveRoots" -> positive, "SimpleRoots" -> simple|>
], rootsFailed];

FindSymmetries::roots = "Root identification was inconclusive. The exact kernel, brackets, center and Cartan generators are available. Try specializing the parameters.";

lieData[{}, _] := <|"StructureConstants" -> {}, "Center" -> {}, "CartanGenerators" -> {},
  "Rank" -> 0, "SimpleFactors" -> {}, "CartanMatrix" -> {}, "LieAlgebra" -> "0"|>;
lieData[v_, data_] := Module[{f, center, c, info, roots, names},
  f = structureConstants[v, data["Planes"]];
  center = NullSpace[Transpose[Flatten /@ f]];
  c = cartanSubalgebra[v, data["Planes"], f];
  info = <|"StructureConstants" -> f,
    "Center" -> If[center === {}, {}, operators[center . v, data]],
    "Rank" -> Length[c], "CartanGenerators" -> operators[c . v, data]|>;
  roots = rootData[v, f, c, Length[center]];
  If[roots === $Failed,
    Message[FindSymmetries::roots];
    Return[Append[info, "LieAlgebra" -> Missing["Unclassified"]]]];
  names = Join[ConstantArray["u(1)", Length[center]], #["Algebra"] & /@ roots["SimpleFactors"]];
  Join[info, roots, <|"LieAlgebra" -> StringRiffle[names, " + "]|>]
];
