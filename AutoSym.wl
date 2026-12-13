(* AutoSym: canonical symmetries of finite interacting SNEG Hamiltonians. *)
BeginPackage["AutoSym`", {"Sneg`"}];

FindSymmetries::usage =
  "FindSymmetries[H, levels] returns the conserved Hermitian quadratic generators and their compact Lie algebra. Use \"Spins\" -> {s[]} for additional local spin rotations, or \"Classify\" -> False for the kernel alone.";
ConservedQ::usage =
  "ConservedQ[H, op] tests the full SNEG commutator [H,op] for exact vanishing.";
FindSymmetryEnhancements::usage =
  "FindSymmetryEnhancements[H, levels, x] finds the real enhancement points of a polynomial family. FindSymmetryEnhancements[H, levels, {x,y,...}] gives disjoint conditions for enhanced dimensions, with at most \"MaxBranches\" (default 256) cases in the elimination.";
FindDiscreteSymmetries::usage =
  "FindDiscreteSymmetries[H, levels] finds mode permutations, particle-hole exchanges and fourth-root rephasings, including antiunitary operations. \"MaxNodes\" -> 100000 bounds the search.";
DiscreteSymmetryElements::usage =
  "DiscreteSymmetryElements[group] enumerates the transformations returned by FindDiscreteSymmetries for groups of order at most \"MaxOrder\" (default 4096).";
SymmetryAction::usage =
  "SymmetryAction[op, transformation] acts on a SNEG polynomial with a unitary or antiunitary transformation from FindDiscreteSymmetries.";
SymmetryAdaptedBasis::usage =
  "SymmetryAdaptedBasis[result] constructs an orthonormal parity and Cartan weight basis for a fermion Fock space with at most \"MaxModes\" (default 8) modes.";
IrrepDecomposition::usage =
  "IrrepDecomposition[result] returns irreducible multiplets, multiplicities and highest-weight SNEG states for a small fermion Fock space.";
SelectionRules::usage =
  "SelectionRules[basis, op] returns nonzero blocks of a SNEG operator between the weight spaces of a SymmetryAdaptedBasis.";

Begin["`Private`"];

Get[FileNameJoin[{DirectoryName[$InputFileName], "Kernel", "Generators.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "Kernel", "LieAlgebra.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "Kernel", "Enhancements.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "Kernel", "Discrete.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "Kernel", "Weights.wl"}]];

End[];
EndPackage[];
