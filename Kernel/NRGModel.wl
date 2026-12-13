(* Local Wolfram Language models for the two NRG Ljubljana initializers.
   The seed includes f[ch,0]. In particular the initializer's default H0
   and Hc must not be added to the supplied Hamiltonian a second time. *)
ExportNRGModel::layout = "Use spinful fermions, one to four channels, at most two impurity orbitals and at most four seed orbitals in total. \"Initializer\" -> \"Legacy\" allows up to five impurities and five channels.";
ExportNRGModel::config = "Expected a flat bath, Lambda > 1, positive BandRescale and Temperature, integer Nmax (1 to 499) and Keep, and a scalar pairing or one pairing per channel.";
ExportNRGModel::option = "Unknown or repeated options: `1`.";
ExportNRGModel::params = "Supply disjoint associations of declared real symbols with numerical values for Parameters and nonnegative HybridizationWidths. Use distinct ASCII alphanumeric parameter names.";
ExportNRGModel::unused = "The following parameter symbols do not occur in the Hamiltonian or requested operators: `1`.";
ExportNRGModel::value = "Coefficient `1` is not finite and numeric at the supplied parameter values.";
ExportNRGModel::expr = "Cannot translate `1`. Check the declared levels, parameters and scalar functions.";
ExportNRGModel::ops = "No compatible initializer representation for `1` among `2`. Supply named Hermitian observables, orbitals or {up, down} fermionic fields and pairs of the same tensor type.";
ExportNRGModel::size = "The untruncated first shell has `1` fermion modes, exceeding MaxModes -> `2`. Raise the limit explicitly or use \"Validation\" -> False.";
ExportNRGModel::dir = "Use a new or empty calculation directory; could not write `1`.";
ExportNRGModel::ed = "Failed to construct a finite, Hermitian, symmetry-resolved occupation-space reference.";

nrgValidator = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName]], "validate.py"}];
SetAttributes[nrgModelFail, HoldFirst];
nrgModelFail[msg_, args___] := (Message[msg, args]; Throw[$Failed, invalid]);
nrgLines[lines_] := StringRiffle[Flatten[lines], "\n"] <> "\n";
nrgNumber[x_] := nrgText[nrgReal[x]];
nrgDecimal[x_] := StringReplace[nrgNumber[x], "e" -> "*10^"];
nrgPairingText[x_] := If[TrueQ[Im[x] == 0], nrgNumber[Re[x]],
  "!(" <> nrgDecimal[Re[x]] <> ")+I*(" <> nrgDecimal[Im[x]] <> ")"];

(* Only emit the scalar language understood by both evaluators. Never
   print arbitrary user symbols or infer a field from its printed name. *)
nrgCoefficient[x_, params_] := Module[{emit, binary},
  binary[op_, args_] := "(" <> StringRiffle[emit /@ args, op] <> ")";
  emit[a_Integer] := ToString[a];
  emit[a_Rational] := "(" <> ToString[a, InputForm] <> ")";
  emit[a_Complex] /; Precision[a] === Infinity := "(" <> ToString[a, InputForm] <> ")";
  emit[Pi] = "Pi";
  emit[Power[E,y_]] := "Exp[" <> emit[y] <> "]";
  emit[Power[y_,1/2]] := "Sqrt[" <> emit[y] <> "]";
  emit[Power[y_,-1/2]] := "(1/Sqrt[" <> emit[y] <> "])";
  emit[Power[y_,n_Integer]] := "((" <> emit[y] <> ")^(" <> emit[n] <> "))";
  emit[y_Plus] := binary[" + ", List @@ y];
  emit[y_Times] := binary["*", List @@ y];
  emit[y:(Sin | Cos | Conjugate)[_]] := SymbolName[Head[y]] <> "[" <> emit[First[y]] <> "]";
  emit[y_Symbol] /; KeyExistsQ[params, y] := params[y];
  emit[y_?NumericQ] := With[{z = nrgValue[y]},
    If[Head[z] === Complex, "(" <> nrgDecimal[Re[z]] <> "+I*(" <> nrgDecimal[Im[z]] <> "))",
      "(" <> nrgDecimal[z] <> ")"]];
  emit[y_] := nrgModelFail[ExportNRGModel::expr, y];
  emit[x]
];

nrgModelFields[orbitals_] := Module[{site},
  site[level_, label_] := Module[{fields = doublet[level], name, args},
    {name,args} = StringSplit[StringDrop[label,-1], "["] /. {s_String} :> {s,""};
    args = If[args === "", "", args <> ", "];
    Thread[Join[conj /@ fields, fields] -> Flatten[Table[name <> "[" <> action <> ", " <>
      args <> spin <> "]", {action, {"CR","AN"}}, {spin, {"UP","DO"}}]]]
  ];
  Association[Join @@ KeyValueMap[site, orbitals]]
];

nrgTerms[op_] := With[{x = Expand[op]}, If[Head[x] === Plus, List @@ x, {x}]];
nrgMonomial[t_] := With[{factors = If[Head[t] === Times, List @@ t, {t}]},
  {Times @@ Select[factors, isnumericQ], Select[factors, !TrueQ[isnumericQ[#]] &]}];

(* A real parameter can make a coefficient complex, e.g. Sqrt[u] for
   negative u. Check every coefficient even when no ED is requested. *)
nrgModelValues[operators_, rules_] := Module[{terms, value},
  terms = Flatten[nrgTerms /@ operators];
  value[c_] := With[{x = Quiet[c /. rules]},
    If[!NumericQ[x], nrgModelFail[ExportNRGModel::value,c]];
    nrgValue[x]];
  value /@ DeleteDuplicates[First[nrgMonomial[#]] & /@ terms]
];

nrgProduct[c_, text_, params_] := Switch[c, 1, text, -1, "-" <> text,
  _, nrgCoefficient[c,params] <> " * " <> text];

nrgExpression[op_, fields_, params_] := Module[{term},
  term[t_] := Module[{c, word, names, text},
    {c,word} = nrgMonomial[t];
    If[word === {}, Return[nrgCoefficient[c, params]]];
    If[Length[word] != 1, nrgModelFail[ExportNRGModel::expr, t]];
    If[Head[First[word]] === nc, word = List @@ First[word]];
    names = fields /@ word;
    If[!AllTrue[names, StringQ], nrgModelFail[ExportNRGModel::expr, t]];
    text = If[Length[names] == 1, First[names], "nc[" <> StringRiffle[names, ", "] <> "]"];
    nrgProduct[c,text,params]
  ];
  StringRiffle[term /@ nrgTerms[op], " +\n    "]
];

(* Recover common SNEG constructors from an already evaluated polynomial.
   Subtract the actual SNEG expression, retaining all unmatched terms and
   the scalar offset. This also handles correlated and spin-flip hopping. *)
nrgModelPart[op_, orbitals_, fields_, params_] := Module[
  {rest = Expand[op], parts = {}, extract, field, c, label, l, r, up, down, bond, local},
  extract[term_, source_] := Module[{next = Expand[rest-term]},
    If[term =!= 0 && (next === 0 || Length[nrgTerms[next]] < Length[nrgTerms[rest]]),
      AppendTo[parts,source]; rest = next]];
  field[level_, spin_] := doublet[level][[2-spin]];
  Do[
    label = orbitals[l];
    c = -Coefficient[rest, -hubbard[l]];
    If[c =!= 0,
      extract[c/2 isozsq[l], nrgProduct[c/2,"isozsq[" <> label <> "]",params]];
      If[Coefficient[rest,-hubbard[l]] =!= 0,
        AppendTo[parts,nrgProduct[c,"hubbard[" <> label <> "]",params]];
        rest = Expand[rest-c hubbard[l]]]];
    {up,down} = Coefficient[rest,number[l,#]] & /@ {UP,DO};
    c = (up+down)/2;
    local = If[c === 0, {}, {nrgProduct[c,"number[" <> label <> "]",params]}];
    If[up =!= down, AppendTo[local,nrgProduct[up-down,"spinz[" <> label <> "]",params]]];
    If[local =!= {}, extract[c number[l] + (up-down) spinz[l],StringRiffle[local," + "]]];
    c = -Coefficient[rest, nc[conj[field[l,DO]],conj[field[l,UP]]]];
    If[c =!= 0, extract[bcs[c,l],"bcs[" <> nrgCoefficient[c,params] <> ", " <> label <> "]"]],
    {l,Keys[orbitals]}];
  Do[
    {l,r} = sites;
    bond = orbitals[l] <> ", " <> orbitals[r] <> "]";
    {up,down} = Coefficient[rest,nc[conj[field[l,#]],field[r,#]]] & /@ {UP,DO};
    If[up === down && up =!= 0,
      extract[genhop[up,l,r], If[zeroQ[up-Conjugate[up]],
        nrgProduct[up,"hop[" <> bond,params], "genhop[" <> nrgCoefficient[up,params] <> ", " <> bond]]],
    {sites,Subsets[Keys[orbitals],{2}]}];
  If[rest =!= 0 || parts === {}, AppendTo[parts,nrgExpression[rest,fields,params]]];
  StringRiffle[parts," +\n    "]
];

nrgModelText[h_, match_, dots_, orbitals_, fields_, params_] := Module[
  {terms = nrgTerms[h], impurity, bath, contains, signs, assign},
  contains[sites_] := With[{modes = Flatten[doublet /@ sites]},
    Function[t, !FreeQ[t, Alternatives @@ Join[modes, conj /@ modes]]]];
  impurity = Select[terms, Not @* contains[match["Channels"]]];
  bath = Select[Complement[terms, impurity], Not @* contains[dots]];
  signs = match["IsospinSigns"];
  assign[name_, op_] := name <> " = " <> nrgModelPart[op, orbitals, fields, params] <> ";";
  nrgLines[{"(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)",
    "def" <> ToString[Length[match["Channels"]]] <> "ch[" <> ToString[Length[dots]] <> "];",
    If[signs === {}, {}, MapThread["nnop[" <> orbitals[#1] <> "] = " <>
      If[#2 == 1, "0;", "-1;"] &, {match["Levels"], signs}]], "",
    assign["H1", Total[impurity]], assign["Hsite0", Total[bath]],
    assign["Hc", Total[Complement[terms, Join[impurity,bath]]]],
    "H = H1 + Hsite0 + Hc;"}]
];

(* An orbital means a creation spinor. The anomalous partner has highest
   component c_down and lower component -c_up, since [S-,c_down]=-c_up. *)
nrgAutomaticOps[dots_, orbitals_, anomalous_, requested_] := Module[{one, iso, spin},
  iso = MemberQ[{"ISO","ISO2","ISOSZ","SU2"},requested];
  spin = !MemberQ[{"ISO","ISO2"},requested];
  one[level_] := With[{id = StringTake[orbitals[level], 1], a = doublet[level]},
    Join[<|"A_" <> id -> level|>, If[iso, <||>, <|"n_" <> id -> number[level]|>],
      <|"Qsq_" <> id -> isozsq[level]|>, If[spin, <|"Sz_" <> id -> spinz[level]|>, <||>],
      If[anomalous, <|"Hole_" <> id -> {Last[a], -First[a]}|>, <||>]]];
  Join[<||>, Sequence @@ (one /@ dots)]
];

(* The type check is on the physical operator, before any symmetry
   projection. In particular a diagonal block alone cannot establish
   that a proposed scalar is invariant. *)
nrgModelOperators[match_, observables_, pairs_, orbitals_, fields_, params_] := Catch[Module[
  {type = match["SymmetryType"], labels = match["QuantumNumbers"], levels = match["Levels"],
   ss, ssz, iso, mod4, q, sz, sp, data, check, expr, call, classify, definitions, spectrum,
   spectra, decls, names, requests, source, scalar, pair, legacy, native, reason},
  ss = MemberQ[labels, "SS"]; ssz = MemberQ[labels, "SSZ"];
  iso = MemberQ[labels, "II"]; mod4 = StringEndsQ[type, "Z4"];
  q = Total[number /@ levels]; sz = Total[spinz /@ levels]; sp = Total[spinplus /@ levels];
  data = <|"Modes" -> match["Modes"], "Levels" -> levels, "Moments" -> {}|>;
  check[test_] := If[!TrueQ[test], Throw[reason, unsuitable]];
  expr[op_] := nrgExpression[op, fields, params];
  call[head_, name_, input_] := "mt" <> head <> "Op[\"" <> name <> "\", " <> input <> "]";
  scalar[op_] := AllTrue[Join[match["Center"], match["Jz"], match["JPlus"]], ConservedQ[op,#] &] &&
    (!mod4 || spinRotationQ[op, data]);
  classify[key_, op_] := Module[
    {name = "as" <> key, orbital = MemberQ[levels, asLevel[op]], level, spin, a, up, down,
     sign, index, input, rendered, split, callback, names, suffixes, tag, ops, old, new, odd, axial},
    reason = "operator " <> key;
    If[!ListQ[op] && !orbital,
      check[zeroQ[Expand[op-conj[op]]]];
      majoranaTerms[op, Join[data, <|"Spins" -> {}|>]];
      Which[
        scalar[op],
          tag = "s"; input = nrgModelPart[op,orbitals,fields,params];
          old = new = {call["Singlet", name, input]},
        mod4 && (!MemberQ[labels,"Q"] || ConservedQ[q,op]) && spinRotationQ[op,data,-1],
          tag = "t"; input = expr[op];
          old = {call["Z4",name,input]}; new = {call["Triplet",name,input]},
        True,
          check[MemberQ[{"QS","SPSU2"}, type]];
          spin = SelectFirst[levels, zeroQ[Expand[op-spinz[#]]] &];
          check[!MissingQ[spin]];
          tag = "t"; old = new = {call["Triplet", name, orbitals[spin]]}];
      Return[<|"Tag" -> tag, "Names" -> {name}, "Suffixes" -> {""}, "Ops" -> {op},
        "Legacy" -> old, "Native" -> new|>]];
    check[!iso || orbital];
    level = asLevel[op];
    a = If[orbital, conj /@ doublet[level], op];
    check[Length[a] == 2 && FreeQ[a, _?InexactNumberQ]];
    {up,down} = a;
    rendered = expr /@ a;
    If[!orbital,
      odd[x_] := zeroQ[Expand[x + (x /. Thread[Keys[fields] -> -Keys[fields]])]];
      check[AllTrue[a, odd]];
      If[MemberQ[labels,"Q"], check[AllTrue[a, zeroQ[Expand[komutator[q,#]-#]] &]]];
      If[ss || ssz,
        axial[x_, m_] := If[mod4, spinRotationQ[x,data,I m],
          zeroQ[Expand[2 komutator[sz,x]-m x]]];
        check[axial[up,1] && axial[down,-1]]];
      If[ss, check[ConservedQ[sp, up] && zeroQ[Expand[komutator[sp,down]-up]] &&
        zeroQ[Expand[komutator[conj[sp],up]-down]]]]];
    index = If[iso, If[match["IsospinSigns"][[First[FirstPosition[levels,level]]]] == 1, "0", "-1"], ""];
    If[iso, callback = StringReplace[orbitals[level], {"[]" -> "[#1, #2]", "[" -> "[#1, ",
      "]" -> ", #2]"}] <> "&"];
    If[ss || ssz,
      input = If[iso, callback <> ", " <> index,
        "If[#2 == UP, " <> First[rendered] <> ", " <> Last[rendered] <> "]&"];
      old = new = {call["Doublet", name, input]};
      suffixes = If[ss, {""}, {"-u","-d"}]; names = {name}; ops = Take[a, Length[suffixes]],
      names = {name <> "_u", name <> "_d"}; suffixes = {"",""}; ops = a;
      split = If[iso, ConstantArray[callback,2], ("(" <> # <> ")&" &) /@ rendered];
      old = MapThread[call["Doublet", #1, #2 <> ", " <> #3] &, {names, split, {"1","0"}}];
      If[iso,
        sign = If[index === "0", 1, -1];
        rendered = MapThread["{" <> #1 <> ", " <> expr[#2] <> "}" &,
          {rendered, {sign conj[down], -sign conj[up]}}]];
      new = MapThread[call["Doublet", #1, #2] &, {names, rendered}]];
    <|"Tag" -> "d", "Names" -> names, "Suffixes" -> suffixes, "Ops" -> ops,
      "Legacy" -> old, "Native" -> new|>
  ];
  definitions = Association @ KeyValueMap[#1 -> classify[#1,#2] &, observables];
  decls = Values[definitions];
  names = Flatten[Lookup[decls, "Names", {}]];
  reason = "colliding generated names";
  check[DuplicateFreeQ[names]];
  spectrum[{left_,right_}] := Module[{a = definitions[left], b = definitions[right], expand},
    reason = "pair " <> left <> "-" <> right;
    check[a["Tag"] === b["Tag"]];
    expand[d_] := If[Length[d["Names"]] == 1,
      ConstantArray[First[d["Names"]], Length[d["Ops"]]], d["Names"]];
    MapThread[{a["Tag"], #1 <> "-" <> #2 <> #3, #4, #5} &,
      {expand[a], expand[b], a["Suffixes"], a["Ops"], b["Ops"]}]
  ];
  spectra = Flatten[spectrum /@ pairs, 1];
  requests = Association @ Table["spec" <> tag -> Cases[spectra, {tag,pair_,_,_} :> pair],
    {tag, {"s","d","t"}}];
  source[backend_] := "Join[{},\n  " <> StringRiffle[Append[Flatten[Lookup[decls, backend, {}]], "{}"],
    ",\n  "] <> "\n]";
  legacy = nrgLines[{"autoSymLegacy = True;", source["Legacy"]}];
  native = nrgLines[{"(* nrginit already read customoperators.m. *)",
    "If[ValueQ[autoSymLegacy], {},", source["Native"] <> "]"}];
  <|"Names" -> names, "Requests" -> Select[requests, # =!= {} &], "Spectra" -> spectra,
    "Scalars" -> Association[Cases[decls, d_ /; d["Tag"] === "s" :> First[d["Names"]] -> First[d["Ops"]]]],
    "Legacy" -> legacy, "Native" -> native|>
], unsuitable];

nrgParamText[settings_, ops_, validation_] := Module[
  {k = settings["Channels"], extra = settings["Extra"], gaps = settings["Pairing"],
   complex = settings["Complex"], count = settings["States"], nmax, keep, spectra, pairs},
  {nmax,keep} = If[validation, {1,count}, Lookup[settings, {"Nmax","Keep"}]];
  pairs = ops["Requests"]; spectra = Length[pairs] > 0;
  nrgLines[{If[extra === <||>, {}, {"[extra]", KeyValueMap[#1 <> "=" <> nrgNumber[#2] &, extra], ""}],
    "[param]", "model=model.m", "symtype=" <> settings["SymmetryType"],
    If[complex, "options=COMPLEX", {}], "band=flat", "discretization=Z", "z=1",
    "Lambda=" <> nrgNumber[settings["Lambda"]], "bandrescale=" <> nrgNumber[settings["BandRescale"]],
    "tri=old", "mMAX=" <> ToString[Max[80, 2 nmax, Ceiling[36/Log[settings["Lambda"]]]]],
    If[settings["SC"], Table["bcsgap" <> ToString[i] <> "=" <>
      nrgPairingText[gaps[[i]]/settings["BandRescale"]], {i,k}], {}],
    "Ninit=0", "Nmax=" <> ToString[nmax], "calc0=true", "keep=" <> ToString[keep],
    "T=" <> nrgNumber[settings["Temperature"]],
    If[ops["Names"] === {}, {}, "ops=" <> StringRiffle[ops["Names"]]],
    If[spectra, {KeyValueMap[#1 <> "=" <> StringRiffle[#2] &, pairs],
      "fdm=true", "fdmmats=true", "savebins=true", "broaden=false", "reim=true"}, {}],
    If[!validation, {}, {"", "keepenergy=-1", "keepmin=0", "safeguard=0", "diagratio=1",
      "diag=" <> If[complex, "zheevd", "dsyevd"], "betabar=1", "prec=1000",
      "dumpflow=" <> ToString[count], "dumpannotated=" <> ToString[count],
      "dumpgroups=false", "dumpscaled=false", "dumpabs=false", "dumpprecision=17",
      "prec_td=17", "width_td=25", "prec_custom=17", "width_custom=25",
      If[spectra, {"prec_xy=17", "clip_tol_imag=0", "mats=4", "emin=1e-12"}, {}]}]}]
];

nrgHandoffReadme[settings_, orbitals_, validation_] := nrgLines[{
  "# AutoSym calculation: " <> settings["SymmetryType"], "",
  "Run `" <> Switch[settings["Initializer"], "Legacy","nrginit", "Native","nrginit++", _,"nrginit++` or `nrginit"] <>
    "`, then `nrg`, in this directory. The input cluster includes site zero.",
  "The flat Z chain starts at the next site. `bcsgap` entries are in units of `bandrescale`.",
  "Regenerate after changing model parameters, channel order or bath assumptions.", "",
  "## Orbital map", "", KeyValueMap["- `" <> ToString[#1,InputForm] <> "` to `" <> #2 <> "`" &, orbitals],
  "", "Hamiltonian and bath allow: " <> StringRiffle[settings["CompatibleTypes"], ", "] <> ".",
  "The selected type must also represent all requested operators. The first field in each pair is adjointed.",
  KeyValueMap["- Skipped `" <> #1 <> "`: " <> #2 <> " cannot be represented." &, settings["RejectedTypes"]],
  If[validation, {"", "## One-shell regression", "",
    "Run `python3 validation/validate.py` here. It uses a fresh temporary directory.",
    "Use `--initializer /path/to/nrginit` or `--solver /path/to/nrg` to select executables.",
    "The validation param fixes Nmax=1. The two records are the seed and the first complete shell.",
    "References give absolute energies and excitation gaps by projection (II and SS expanded to 2Iz and 2Sz).",
    "`annotated.dat` gives gaps in physical units; add `E0` from `flow.jsonl` for absolute energies.",
    "Thermal columns use the shell temperature; FDM spectra use T. Complex values are [real, imaginary].",
    "To regenerate independently, run `math -noinit -noprompt -script /path/to/validation/reference.wl`",
    "from the AutoSym source directory. The script prints the new calculation directory."}, {}]}];

Options[ExportNRGModel] = {"Bath" -> "Flat", "Lambda" -> 2, "BandRescale" -> 1,
  "Pairing" -> 0, "Parameters" -> <||>, "HybridizationWidths" -> <||>,
  "SymmetryType" -> Automatic, "Observables" -> Automatic, "Correlators" -> Automatic,
  "Nmax" -> 40, "Keep" -> 1000, "Temperature" -> 1/4, "Initializer" -> "Both",
  "Validation" -> True, "MaxModes" -> 12};
ExportNRGModel[dir_String, h_, specs_List, channels_List, opts:OptionsPattern[]] := Catch[Module[
  {levels = asLevel /@ specs, ends = asLevel /@ channels, k = Length[channels], dots, orbitals, fields,
   lambda = OptionValue["Lambda"], band = OptionValue["BandRescale"], gaps = OptionValue["Pairing"],
   temperature = OptionValue["Temperature"], nmax = OptionValue["Nmax"], keep = OptionValue["Keep"],
   parameters = OptionValue["Parameters"], widths = OptionValue["HybridizationWidths"],
   type = OptionValue["SymmetryType"], obs = OptionValue["Observables"], pairs = OptionValue["Correlators"],
   initializer = OptionValue["Initializer"], validation = OptionValue["Validation"], limit = OptionValue["MaxModes"],
   path = ExpandFileName[dir], modes, keys, names, params, extra, rules, chain, possible, candidates,
   match, ops, automatic, anomalous, hole, model, complex, settings, files, reference, write,
   options = First /@ Flatten[{opts}], rejected = <||>, unused},
  If[!DuplicateFreeQ[options] || !SubsetQ[First /@ Options[ExportNRGModel],options],
    nrgModelFail[ExportNRGModel::option,options]];
  If[FileExistsQ[path] && (!DirectoryQ[path] || FileNames[All, path] =!= {}),
    nrgModelFail[ExportNRGModel::dir, path]];
  dots = Select[levels, !MemberQ[ends,#] &];
  If[!MemberQ[{"Both","Legacy","Native"}, initializer] || k < 1 || k > 5 || Length[dots] > 5 ||
     (initializer =!= "Legacy" && (Length[levels] > 4 || Length[dots] > 2 || k > 4)),
    nrgModelFail[ExportNRGModel::layout]];
  If[!ListQ[gaps], gaps = ConstantArray[gaps,k]];
  If[OptionValue["Bath"] =!= "Flat" || !BooleanQ[validation] || !IntegerQ[nmax] || !(1 <= nmax <= 499) ||
     !IntegerQ[keep] || keep < 1 || !TrueQ[nrgReal[lambda] > 1 && nrgReal[band] > 0 &&
       nrgReal[temperature] > 0 && 36/Log[lambda] <= 998] || Length[gaps] != k || !VectorQ[gaps, NumericQ],
    nrgModelFail[ExportNRGModel::config]];
  Scan[nrgValue, gaps];
  modes = 2 (Length[levels]+k);
  If[validation && !TrueQ[modes <= limit], nrgModelFail[ExportNRGModel::size, modes, limit]];
  If[!AssociationQ[parameters] || !AssociationQ[widths] || !AllTrue[Values[widths], nrgReal[#] >= 0 &],
    nrgModelFail[ExportNRGModel::params]];
  keys = Join[Keys[parameters], Keys[widths]];
  If[!DuplicateFreeQ[keys] || !AllTrue[keys, MemberQ[listrealconstants,#] && Head[#] === Symbol &&
       StringMatchQ[SymbolName[#], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &],
    nrgModelFail[ExportNRGModel::params]];
  unused = Select[keys, FreeQ[{h,obs},#] &];
  If[unused =!= {}, nrgModelFail[ExportNRGModel::unused,unused]];
  names = (If[KeyExistsQ[widths,#], "asGamma", "as"] <> SymbolName[#] &) /@ keys;
  If[!DuplicateFreeQ[names], nrgModelFail[ExportNRGModel::params]];
  extra = AssociationThread[names, Join[Values[parameters],Values[widths]]];
  Scan[nrgReal, Values[extra]];
  params = AssociationThread[keys, MapThread[If[KeyExistsQ[widths,#1],
    "Sqrt[2*" <> nrgDecimal[band] <> "*extra" <> #2 <> "/Pi]", "extra" <> #2] &, {keys,names}]];
  rules = Normal[Join[parameters, Sqrt[2 band #/Pi] & /@ widths]];
  chain = If[AllTrue[gaps,zeroQ], "ParticleHoleSymmetric", "Superconducting"];
  possible = NRGSymmetry[h, levels, ends, "Chain" -> chain, "SymmetryType" -> type];
  If[possible === $Failed, Return[$Failed]];
  candidates = If[type === Automatic, possible["CompatibleTypes"], {type}];
  orbitals = AssociationThread[Join[dots,ends], Join[Take[{"d[]","a[]","b[]","e[]","g[]"},Length[dots]],
    Table["f[" <> ToString[i] <> "]", {i,0,k-1}]]];
  fields = nrgModelFields[orbitals];
  automatic = obs === Automatic;
  anomalous = chain === "Superconducting" || !possible["SeedSymmetries"]["Charge"];
  If[automatic, obs = nrgAutomaticOps[dots,orbitals,anomalous,type]];
  If[!AssociationQ[obs] || !AllTrue[Keys[obs], StringQ[#] &&
       StringMatchQ[#, RegularExpression["[A-Za-z][A-Za-z0-9_]*"]] &],
    nrgModelFail[ExportNRGData::names]];
  If[pairs === Automatic,
    pairs = {#,#} & /@ Keys[obs];
    If[automatic && anomalous, pairs = pairs /. {hole_String, hole_String} /; StringStartsQ[hole,"Hole_"] :>
      {StringReplace[hole,"Hole_" -> "A_"], hole}]];
  If[!MatchQ[pairs, {{_String,_String}...}] || !DuplicateFreeQ[pairs] || !SubsetQ[Keys[obs], Flatten[pairs]],
    nrgModelFail[ExportNRGModel::ops, pairs, candidates]];
  Do[
    match = If[t === possible["SymmetryType"], possible, NRGSymmetry[h, levels, ends,
      "Chain" -> chain, "SymmetryType" -> t]];
    ops = nrgModelOperators[match, obs, pairs, orbitals, fields, params];
    If[AssociationQ[ops], Break[]];
    rejected[t] = ops, {t, candidates}];
  If[!AssociationQ[ops], nrgModelFail[ExportNRGModel::ops, DeleteDuplicates[Values[rejected]], candidates]];
  type = match["SymmetryType"];
  model = nrgModelText[h,match,dots,orbitals,fields,params];
  complex = !FreeQ[nrgModelValues[Flatten[{h,Values[obs]}],rules], _Complex] ||
    AnyTrue[gaps, !zeroQ[Im[#]] &] || StringContainsQ[model <> ops["Legacy"], RegularExpression["\\bI\\b"]];
  settings = <|"SymmetryType" -> type, "CompatibleTypes" -> possible["CompatibleTypes"], "RejectedTypes" -> rejected,
    "Channels" -> k, "Lambda" -> lambda, "BandRescale" -> band, "Temperature" -> temperature,
    "Pairing" -> gaps, "SC" -> MemberQ[{"SPSU2","SPU1","SPZ4","P"}, type],
    "Nmax" -> nmax, "Keep" -> keep, "Extra" -> extra, "Complex" -> complex,
    "States" -> 2^modes, "Initializer" -> initializer|>;
  files = <|"model.m" -> model, "param" -> nrgParamText[settings,ops,False],
    "README.md" -> nrgHandoffReadme[settings,orbitals,validation]|>;
  If[initializer =!= "Native", files["customoperators.m"] = ops["Legacy"]];
  If[initializer =!= "Legacy", files["modeloperators.m"] = ops["Native"]];
  If[validation,
    reference = nrgReference[h /. rules, match, ops, rules, settings];
    files["validation/param"] = nrgParamText[settings,ops,True];
    files["validation/expected.json"] = ExportString[reference, "RawJSON"];
    files["validation/validate.py"] = Import[nrgValidator, "Text"];
    files["validation/reference.wl"] = nrgReproducer[h, levels, ends, keys, {opts}]];
  If[!AllTrue[Values[files], StringQ], nrgModelFail[ExportNRGModel::dir, path]];
  If[!DirectoryQ[path] && !StringQ[CreateDirectory[path]], nrgModelFail[ExportNRGModel::dir,path]];
  If[validation, CreateDirectory[FileNameJoin[{path,"validation"}]]];
  write[name_, text_] := If[!StringQ[Export[FileNameJoin[{path,name}], text, "Text", CharacterEncoding -> "UTF8"]],
    nrgModelFail[ExportNRGModel::dir, name]];
  KeyValueMap[write, files];
  <|"Directory" -> path, "SymmetryType" -> type, "CompatibleTypes" -> possible["CompatibleTypes"], "RejectedTypes" -> rejected,
    "Orbitals" -> orbitals, "Operators" -> ops["Names"], "Requests" -> ops["Requests"],
    "Validation" -> validation|>
], invalid];
