MultipletBasis::algebra = "Expected a classified fermionic symmetry with only U(1) and SU(2) factors.";
MultipletBasis::ladder = "Could not verify the SU(2) generators or the complete orthonormal multiplet basis.";
MultipletBasis::phase = "Use Automatic or a list of `1` exact numbers of unit modulus for \"LadderPhases\".";
MultipletBasis::energy = "Expected an invariant Hamiltonian with exact algebraic matrix elements. Could not verify a common energy for all projections of each multiplet.";
ReducedMatrixElements::basis = "Supply the result of MultipletBasis and an exact SNEG operator.";

badLadder[] := (Message[MultipletBasis::ladder]; Throw[$Failed, invalid]);

(* For A1 the coroot weight is 2m. Identify these integers numerically,
   then solve for the physical Jz operators in the exact Cartan basis. *)
spinAxes[result_, blocks_] := Module[{roots, weights, labels, rows, axes},
  roots = Lookup[result, "SimpleRoots", {}];
  If[roots === {}, Return[{}]];
  weights = Lookup[blocks, "Weight"];
  labels = Table[2 (roots . (result["CartanNormalization"] . N[w, 50])) /
    (# . # & /@ roots), {w, weights}];
  If[!TrueQ[Max[Abs[labels-Round[labels]]] < 10^-12], badLadder[]];
  labels = Round[labels];
  rows = pivotColumns[Transpose[weights]];
  If[Length[rows] != result["Rank"], badLadder[]];
  axes = LinearSolve[weights[[rows]], labels[[rows]]/2];
  If[!AllTrue[Flatten[2 weights . axes - labels], zeroQ], badLadder[]];
  Expand[Transpose[axes] . result["CartanGenerators"]]
];

(* On this Lie algebra ad(Jz) has eigenvalues 0,+1,-1. Project a
   generator onto the +1 root space and normalize [J+,J-] = 2 Jz.
   The first nonzero matrix element, counting the first mode as the
   least significant bit, fixes the phase relative to the first site. *)
raisingOperator[z_, generators_, states_, order_, phase_] := Module[
  {comm, op, m, anchor, norm2, scale},
  Do[comm = Expand[komutator[z, g]]; If[!zeroQ[comm], Break[]], {g, generators}];
  op = Expand[(comm + komutator[z, comm])/2];
  m = matrixrepresentationvcsparse[op, states][[order, order]];
  anchor = SelectFirst[Sort[m["NonzeroPositions"]], !zeroQ[Extract[m, #]] &];
  If[MissingQ[anchor], badLadder[]];
  anchor = Extract[m, anchor];
  norm2[a_] := Total[Abs[a["NonzeroValues"]]^2];
  scale = Simplify[phase Conjugate[anchor]/Abs[anchor] *
    Sqrt[2 norm2[matrixrepresentationvcsparse[z, states]]/norm2[m]]];
  op = Expand[scale op];
  If[!zeroQ[Expand[komutator[z, op]-op]] ||
     !zeroQ[Expand[komutator[op, conj[op]]-2 z]], badLadder[]];
  op
];

(* Diagonalize only the highest-weight copies. All descendants must use
   the same rotation, including within degenerate eigenspaces. *)
energyCopies[highest_, mat_] := Module[{groups},
  groups = splitWeight[weightBlock[highest["Parity"], {}, highest["Vectors"]], mat];
  groups = Sort[groups, First[#1["Weight"]] < First[#2["Weight"]] &];
  Join[highest, <|"Vectors" -> Join @@ Lookup[groups, "Vectors"],
    "Energies" -> Flatten[ConstantArray[First[#["Weight"]], Length[#["Vectors"]]] & /@ groups]|>]
];

(* Each projection has the same copy order as the highest-weight rows.
   A row stores ket coefficients, hence right multiplication by J_-^T. *)
completeMultiplet[highest_, lower_, centers_] := Module[
  {spins = highest["DynkinLabels"]/2, v = highest["Vectors"], charges, vectors, descend},
  charges = Simplify[Conjugate[First[v]] . # . First[v] & /@ centers];
  descend[rows_, j_, a_] := FoldList[
    Simplify[#1 . a/Sqrt[(j+#2) (j-#2+1)]] &, rows, Range[j, -j+1, -1]];
  vectors = {v};
  Do[vectors = Join @@ (descend[#, spins[[i]], lower[[i]]] & /@ vectors), {i, Length[spins]}];
  Join[highest, <|"Spins" -> spins, "Charges" -> charges,
    "Projections" -> Tuples[Range[#, -#, -1] & /@ spins], "Vectors" -> vectors|>]
];

Options[MultipletBasis] = Join[Options[SymmetryAdaptedBasis],
  {"LadderPhases" -> Automatic, "Hamiltonian" -> None}];
MultipletBasis[result_Association, OptionsPattern[]] := Catch[Block[{BASIS}, Module[
  {phases = OptionValue["LadderPhases"], h = OptionValue["Hamiltonian"], n, basis, states,
   highest, axes, order, raises},
  If[!KeyExistsQ[result, "SimpleFactors"] || result["Spins"] =!= {} ||
     !AllTrue[result["SimpleFactors"], #["Type"] === "A1" &],
    Message[MultipletBasis::algebra]; Return[$Failed]];
  n = Length[result["SimpleFactors"]];
  If[phases === Automatic, phases = ConstantArray[1, n]];
  If[!ListQ[phases] || Length[phases] != n || !FreeQ[phases, _?InexactNumberQ] ||
     !AllTrue[phases, NumericQ[#] && zeroQ[# Conjugate[#]-1] &],
    Message[MultipletBasis::phase, n]; Return[$Failed]];
  basis = SymmetryAdaptedBasis[result, "MaxModes" -> OptionValue["MaxModes"]];
  If[basis === $Failed, Return[$Failed]];
  states = basis["FockStates"];
  highest = highestWeights[result, basis];
  axes = spinAxes[result, basis["Blocks"]];
  order = Ordering[FromDigits[Reverse[List @@ #], 2] & /@ states];
  raises = MapThread[raisingOperator[#1, result["Generators"], states, order, #2] &, {axes, phases}];
  assembleMultiplets[basis["Levels"], states, highest, axes, raises, result["Center"], h]
]], invalid];

(* Both the discovered algebra and a fixed NRG subgroup supply their
   highest weights in the current SNEG basis. Check the entire Fock space. *)
assembleMultiplets[levels_, states_, input_, axes_, raises_, center_, h_] := Module[
  {highest = input, lower, centers, multiplets, rows, mat, energies},
  If[h =!= None,
    majoranaTerms[h, modeData[levels, {}]];
    mat = algebraicFockMatrix[h, states];
    If[mat === $Failed, Message[MultipletBasis::energy]; Throw[$Failed, invalid]];
    highest = energyCopies[#, mat] & /@ highest];
  lower = Conjugate[matrixrepresentationvcsparse[#, states]] & /@ raises;
  centers = matrixrepresentationvcsparse[#, states] & /@ center;
  multiplets = completeMultiplet[#, lower, centers] & /@ highest;
  rows = Join @@ (Join @@ #["Vectors"] & /@ multiplets);
  If[Length[rows] != Length[states] ||
     !AllTrue[Flatten[rows . ConjugateTranspose[rows] - IdentityMatrix[Length[states]]], zeroQ],
    badLadder[]];
  If[h =!= None,
    energies = Flatten[ConstantArray[#["Energies"], #["Dimension"]] & /@ multiplets];
    If[!AllTrue[Flatten[rows . Transpose[mat] - energies rows], zeroQ],
      Message[MultipletBasis::energy]; Throw[$Failed, invalid]]];
  <|"Levels" -> levels, "FockStates" -> states, "Center" -> center,
    "Jz" -> axes, "JPlus" -> raises, "Multiplets" -> multiplets|>
];

(* For fixed bra and ket spins the CG matrices form an orthogonal
   operator basis. Their squared norm is (2 Jbra+1)/(2 K+1) per factor.
   Project each component separately, including for reducible input. *)
reducedBlocks[bra_, ket_, mat_, i_, j_] := Module[
  {b = bra["Spins"], k = ket["Spins"], ranks, entries, block, q, cg, reduced},
  ranks = Tuples[MapThread[Range[Abs[#1-#2], #1+#2] &, {b, k}]];
  entries = Flatten[Last[Reap[Do[
    block = Simplify[restrict[bra["Vectors"][[s]], mat, ket["Vectors"][[t]]]];
    If[!AllTrue[Flatten[block], zeroQ],
      Sow[{bra["Projections"][[s]], ket["Projections"][[t]], block}]],
    {s, bra["Dimension"]}, {t, ket["Dimension"]}]]], 1];
  Do[
    q = group[[1,1]] - group[[1,2]];
    Do[
      If[!AllTrue[rank - Abs[q], NonNegative], Continue[]];
      cg[mb_, mk_] := Times @@ MapThread[ClebschGordan,
        {Transpose[{k, mk}], Transpose[{rank, q}], Transpose[{b, mb}]}];
      reduced = Simplify[(Times @@ (2 rank+1))/bra["Dimension"] Total[
        (cg[#[[1]], #[[2]]] #[[3]] &) /@ group]];
      If[!AllTrue[Flatten[reduced], zeroQ],
        Sow[<|"Bra" -> i, "Ket" -> j, "Ranks" -> rank, "Component" -> q, "Matrix" -> reduced|>]],
      {rank, ranks}],
    {group, GatherBy[entries, #[[1]]-#[[2]] &]}]
];

ReducedMatrixElements[basis_Association, op_] := Module[{mat, multiplets},
  If[!KeyExistsQ[basis, "Multiplets"] || !FreeQ[op, _?InexactNumberQ],
    Message[ReducedMatrixElements::basis]; Return[$Failed]];
  mat = operatorMatrix[basis, op];
  If[mat === $Failed, Return[$Failed]];
  multiplets = basis["Multiplets"];
  Flatten[Last[Reap[Do[reducedBlocks[multiplets[[i]], multiplets[[j]], mat, i, j],
    {i, Length[multiplets]}, {j, Length[multiplets]}]]], 1]
];
