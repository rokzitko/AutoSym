(* For small clusters keep the full Fock space. A row of V contains ket
   coefficients, so a matrix between two subspaces is Conjugate[V].M.W^T. *)
SymmetryAdaptedBasis::input = "Provide a classified, purely fermionic result with exact numerical Cartan generators and at most `1` modes.";
SymmetryAdaptedBasis::diag = "The exact eigenspaces of a symmetry operator could not be resolved.";
SelectionRules::op = "The operator must use fermion modes from the supplied Fock basis.";
IrrepDecomposition::roots = "The root data or highest-weight dimension check failed.";

weightBlock[p_, w_, v_] := <|"Parity" -> p, "Weight" -> w, "Vectors" -> v|>;
restrict[bra_, op_, ket_] := Conjugate[bra] . op . Transpose[ket];

parityBlocks[states_] := Module[{parity, groups, rows = IdentityMatrix[Length[states]]},
  parity[i_] := (-1)^Total[List @@ states[[i]]];
  groups = GatherBy[Range[Length[states]], parity];
  Table[weightBlock[parity[First[g]], {}, rows[[g]]], {g, groups}]
];

splitWeight[block_, mat_, head_:SymmetryAdaptedBasis] := Module[
  {v = block["Vectors"], sub, values, eig, groups},
  sub = Simplify[restrict[v, mat, v]];
  If[DiagonalMatrixQ[sub],
    values = Diagonal[sub]; eig = IdentityMatrix[Length[v]],
    {values, eig} = Eigensystem[sub];
    If[!VectorQ[values, NumericQ] || MatrixRank[eig] != Length[v],
      With[{h = head}, Message[h::diag]]; Throw[$Failed, invalid]]];
  groups = GatherBy[Range[Length[v]], Simplify[values[[#]]] &];
  Table[weightBlock[block["Parity"], Append[block["Weight"], values[[First[indices]]]],
    Simplify[Orthogonalize[eig[[indices]]] . v]], {indices, groups}]
];

Options[SymmetryAdaptedBasis] = {"MaxModes" -> 8};
SymmetryAdaptedBasis[result_Association, OptionsPattern[]] := Catch[Block[{BASIS}, Module[
  {n = Length[result["Modes"]], limit = OptionValue["MaxModes"], states,
   blocks, mat, levels = result["Levels"]},
  If[result["Spins"] =!= {} || n > limit || !KeyExistsQ[result, "CartanGenerators"] ||
     !FreeQ[result["LieAlgebra"], _Missing],
    Message[SymmetryAdaptedBasis::input, limit]; Return[$Failed]];
  states = If[n == 0, {vc[]}, nonebasisvc[levels][[1,2]]];
  blocks = parityBlocks[states];
  Do[
    mat = matrixrepresentationvcsparse[op, states];
    If[!AllTrue[mat["NonzeroValues"], NumericQ],
      Message[SymmetryAdaptedBasis::input, limit]; Throw[$Failed, invalid]];
    blocks = Flatten[splitWeight[#, mat] & /@ blocks, 1],
    {op, result["CartanGenerators"]}];
  <|"Levels" -> levels, "FockStates" -> states, "Blocks" -> blocks|>
]], invalid];

operatorMatrix[basis_, op_] := Block[{BASIS},
  makebasis[basis["Levels"]];
  If[!AllTrue[Cases[op, x_?operatorQ[___], {0, Infinity}],
      TrueQ[fermionQ[Head[#]]] && TrueQ[goodopQ[#]] &],
    Message[SelectionRules::op]; Return[$Failed]];
  matrixrepresentationvcsparse[op, basis["FockStates"]]
];

SelectionRules[basis_Association, op_] := Module[
  {mat, v, ket, m, anti = False},
  If[AssociationQ[op],
    If[!KeyExistsQ[op, "Matrix"] || !BooleanQ[op["Antiunitary"]] ||
       op["Levels"] =!= basis["Levels"] || op["FockStates"] =!= basis["FockStates"],
      Message[SelectionRules::op]; Return[$Failed]];
    mat = op["Matrix"]; anti = op["Antiunitary"],
    mat = operatorMatrix[basis, op]];
  If[mat === $Failed, Return[$Failed]];
  v = Lookup[basis["Blocks"], "Vectors"];
  ket = If[anti, Conjugate[v], v];
  Flatten[Last[Reap[Do[
    m = Simplify[restrict[v[[i]], mat, ket[[j]]]];
    If[!AllTrue[Flatten[m], zeroQ], Sow[<|"Bra" -> i, "Ket" -> j, "Matrix" -> m|>]],
    {i, Length[v]}, {j, Length[v]}]]], 1]
];

(* A vector is highest weight iff every projection of every generator
   onto a positive-root neighbor vanishes. No phase convention for ladder
   operators is needed, including when a multiplet occurs several times. *)
Options[IrrepDecomposition] = Options[SymmetryAdaptedBasis];
IrrepDecomposition[result_Association, opts:OptionsPattern[]] := Catch[Block[{BASIS}, Module[
  {basis = SymmetryAdaptedBasis[result, opts]},
  If[basis === $Failed, Return[$Failed]];
  (Append[KeyDrop[#, "Vectors"], "States" -> Expand[#["Vectors"] . basis["FockStates"]]] &) /@
    highestWeights[result, basis]
]], invalid];

highestWeights[result_, basis_] := Module[{states = basis["FockStates"]},
  makebasis[basis["Levels"]];
  weightMultiplets[result, basis["Blocks"],
    If[Lookup[result, "PositiveRoots", {}] === {}, {},
      matrixrepresentationvcsparse[#, states] & /@ result["Generators"]],
    Length[states], IrrepDecomposition]
];

(* Shared by states and operators. The matrices represent the generators
   in the coordinates of the block rows; total is the dimension checked. *)
weightMultiplets[result_, blocks_, matrices_, total_, head_] := Module[
  {simple, positive, rho, weights, records,
   v, higher, raised, copies, lambda, labels, dim, tol = 10^-12, multiplets},
  positive = Lookup[result, "PositiveRoots", {}];
  If[positive =!= {},
    simple = result["SimpleRoots"];
    rho = Total[positive]/2;
    weights = (result["CartanNormalization"] . N[#["Weight"], 50] &) /@ blocks];
  records = Reap[Do[
    v = blocks[[i]]["Vectors"];
    copies = v; labels = {}; dim = 1;
    If[positive =!= {},
      lambda = weights[[i]];
      higher = Select[Range[Length[blocks]], Function[j,
        blocks[[i]]["Parity"] == blocks[[j]]["Parity"] &&
          AnyTrue[positive, Norm[weights[[j]] - lambda - #] < tol &]]];
      If[higher =!= {},
        raised = Join @@ Lookup[blocks[[higher]], "Vectors"];
        copies = NullSpace[Join @@ (restrict[raised, #, v] & /@ matrices)];
        If[copies === {}, Continue[]];
        copies = Simplify[Orthogonalize[copies] . v]];
      labels = (2 (# . lambda)/(# . #) &) /@ simple;
      dim = Times @@ ((positive . (lambda+rho))/(positive . rho));
      If[Max[Abs[labels-Round[labels]]] > tol || Min[Round[labels]] < 0 ||
         Abs[dim-Round[dim]] > tol || Round[dim] < 1,
        With[{h = head}, Message[h::roots]]; Throw[$Failed, invalid]]];
    Sow[<|"Parity" -> blocks[[i]]["Parity"], "HighestWeight" -> blocks[[i]]["Weight"],
      "DynkinLabels" -> Round[labels], "Dimension" -> Round[dim],
      "Multiplicity" -> Length[copies], "Vectors" -> copies|>],
    {i, Length[blocks]}]];
  multiplets = Flatten[Last[records], 1];
  If[Total[(#["Dimension"] #["Multiplicity"] &) /@ multiplets] != total,
    With[{h = head}, Message[h::roots]]; Throw[$Failed, invalid]];
  multiplets
];
