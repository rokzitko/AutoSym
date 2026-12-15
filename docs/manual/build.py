"""Typeset the repository's Markdown chapters from their checked-in results."""
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "generated"
OUT.mkdir(exist_ok=True)

# The bibliography is also the map from the papers linked on GitHub.
papers = {}
for entry in (HERE / "references.bib").read_text().split("@")[1:]:
    key = entry.split("{", 1)[1].split(",", 1)[0]
    for field, url in [("doi", "https://doi.org/"), ("eprint", "https://arxiv.org/abs/")]:
        value = re.search(field + r"=\{([^}]+)\}", entry)
        if value:
            papers[url + value[1]] = key


def link(match):
    label, url = match.groups()
    if url in papers:
        return f"{label} AUTOCITE{papers[url]}END"
    if url.startswith(("https://doi.org/", "https://arxiv.org/abs/")):
        raise ValueError(f"Missing bibliography entry for {url}")
    if url.startswith("https:"):
        return match[0]
    if "#" in url:
        return f"[{label}](#{url.split('#')[-1]})"
    if url.endswith("/README.md"):
        return f"[{label}](#page-{Path(url).parent.name})"
    if url.endswith(".wlt"):
        return f"{label} (`Tests/{Path(url).name}`)"
    return label


def tables(tex):
    # Pipe tables specify alignment but not the paragraph measures needed in print.
    def format_table(match):
        body = match[1]
        if "StructureConstants" in body:
            columns = r"P{.37\linewidth}P{.58\linewidth}"
        elif "With spin SU" in body:
            columns = "".join(r"P{." + w + r"\linewidth}" for w in ["19","17","14","16","18"])
        elif "Coefficient and operator" in body:
            columns = r"P{.21\linewidth}P{.74\linewidth}"
        elif "Quadratic dimension" in body:
            columns = r"P{.37\linewidth}P{.20\linewidth}P{.33\linewidth}"
        elif "representative point" in body:
            columns = r"P{.32\linewidth}rP{.39\linewidth}"
        elif "Island correlation" in body:
            columns = "ccccc"
        else:
            raise ValueError("Check print widths for " + body[:130])
        body = re.sub(r"\\endhead.*?\\endlastfoot", "", body, flags=re.S)
        return (r"\begin{center}\small\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.2}"
                "\n" + r"\begin{tabular}{@{}" + columns + r"@{}}" + body +
                r"\bottomrule\end{tabular}\end{center}")
    return re.sub(r"\\begin\{longtable\}[^\n]*(.*?)\\end\{longtable\}", format_table, tex, flags=re.S)


# Concept entries refer to the sections explaining them. The public function
# entries are generated from the reference headings below.
index = {
    "fields-phases-and-canonical-transformations": ["canonical transformations", "Fock order"],
    "spin-and-charge-on-a-single-level": ["isospin", "Hubbard atom"],
    "real-fields-and-the-operator-basis": ["Majorana normalization", "Clifford algebra"],
    "lie-algebras-and-what-their-labels-mean": ["Lie algebra", "center", "Cartan subalgebra"],
    "weights-roots-and-the-two-representations": ["roots", "weights", "Dynkin labels"],
    "global-identifications": ["global symmetry group"],
    "discrete-symmetry-and-antiunitarity": ["antiunitarity", "projective representation"],
    "which-degeneracy-follows": ["Kramers degeneracy"],
    "conserved-quantities-and-the-commutant": ["commutant", "integrability"],
    "odd-charges-and-strong-pairing": ["parity pairing", "zero modes"],
    "dynamics-as-an-operator-eigenvalue-problem": ["eigenoperators", "frequency sign"],
    "the-continuous-constraint-matrix": ["constraint matrix", "Majorana planes"],
    "identifying-the-compact-lie-algebra": ["Lie algebra!identification", "centralizer"],
    "finding-parameter-manifolds": ["rank certificate", "enhanced symmetry"],
    "removing-functions-and-products": ["double commutant theorem"],
    "discrete-maps-and-their-state-matrices": ["sign equations", "vacuum phase"],
    "weights-highest-states-and-tensor-operators": ["highest weight", "Weyl dimension formula"],
    "inverting-the-tensor-expansion": ["reduced matrix elements"],
    "operator-multiplets-and-invariant-correlators": ["operator multiplets", "Schur's lemma"],
    "searching-for-exact-frequencies": ["eigenoperators!leakage"],
    "finding-enhanced-symmetry": ["Hund exchange", "enhanced symmetry"],
    "operator-multiplets-and-correlator-identities": ["correlator identities", "Spin(7)"],
    "parallel-dots-what-is-dark": ["dark orbital", "parallel dots"],
    "exchanging-spin-and-charge": ["spin-charge interchange", "Kondo effect"],
    "pair-ladders-around-a-triangle": ["eta pairing", "flux"],
    "a-spin-one-adsorbate-and-its-auxiliary-states": ["anisotropy", "physical projection"],
    "a-local-integral-at-a-majorana-contact": ["Majorana edge"],
    "three-spinless-dots-and-conjugate-multiplets": ["SU(3)", "triple dots"],
    "assisted-hopping-and-a-nonlinear-reflection": ["assisted hopping", "duality"],
    "three-orbital-impurities": ["Kanamori model", "Dworin--Narath model"],
    "larmor-precession-and-a-local-knight-shift": ["Knight shift", "Larmor frequency"],
    "blocking-on-a-floating-superconducting-island": ["blocked orbitals", "Richardson pairing"],
    "two-islands-and-a-shared-screening-spin": ["mirror symmetry", "overscreened doublet"],
    "andreev-qubits": ["Andreev pair qubit", "projective representation"],
    "spin-qubit": ["Andreev spin qubit", "dark fermion"],
    "from-a-finite-cluster-to-nrg-ljubljana": ["NRG Ljubljana", "Wilson chain"],
    "predict-spectra-and-response-functions": ["Lehmann representation", "susceptibility"],
    "extend-a-cluster-into-a-reservoir": ["bath extension"],
    "a-sum-rule-away-from-the-enhancement": ["spectral moments", "dark orbital"],
    "a-one-body-spin-orbit-perturbation": ["spin-orbit coupling"],
    "why-pair-rotations-return": ["Dworin--Narath model", "symplectic symmetry"],
    "which-orbital-responses-coincide": ["orbital susceptibility", "quadrupole"],
    "charge-and-pair-phase-on-a-proximitized-dot": ["Anderson model!superconducting", "Nambu Green's function"],
    "bond-current-and-nonlocal-pairing-between-two-impurities": ["two-impurity Anderson model", "nonlocal pairing"],
}


def chapter(name, source, split=False, figures=()):
    md = (ROOT / source / "README.md").read_text()
    if name == "start":
        md = "# Getting started\n\n" + md.split("## Getting started\n")[1].split("## Where")[0]
    if split:
        intro, chapters = md.split("\n## ", 1)
        first, rest = chapters.split("\n", 1)
        md = "# " + first + "\n\n" + intro.split("\n", 1)[1].strip() + "\n"
        md += re.sub(r"^#(?=#+ )", "", rest, flags=re.M)
    md = re.sub(r"\[([^\]\n]+)\]\(([^)]+)\)", link, md)
    # A study's shell command and interactive setup are given in the reading
    # instructions. Retain the script path next to the executable excerpt.
    md = re.sub(r"<!-- calculation -->.*?```wl\n",
                f"## Calculation\n\n`Examples/{name}/{name}.wl`\n\n```wl\n", md, flags=re.S)
    md = md.replace("```text\n", "AUTORESULT\n\n```text\n")
    tex = subprocess.check_output(
        ["pandoc", "-f", "gfm+tex_math_dollars+tex_math_gfm", "-t", "latex", "--wrap=none",
         "--top-level-division=chapter", "--syntax-highlighting=none"],
        text=True, input=md)
    tex = re.sub(r" AUTOCITE(\w+)END", r"~\\cite{\1}", tex)
    # A link to a whole README leads to the first chapter taken from it.
    if name != "start":
        first, rest = tex.split("\n", 1)
        tex = first + r"\label{page-" + Path(source).name + "}\n" + rest
    tex = tex.replace(r"\mathbf", r"\symbf").replace(r"\boldsymbol", r"\symbf")
    tex = tex.replace(r"\label{calculation}", r"\label{calculation-" + name + "}")
    tex = tex.replace("AUTORESULT\n\n\\begin{verbatim}", "\\resultlabel\n\\begin{verbatim}")
    tex = tables(tex)
    if name == "reference":
        tex = re.sub(r"\\subsection\{(\w+)\}", r"\g<0>\\index{\1@\\texttt{\1}}", tex)
    for label in re.findall(r"\\label\{([^}]+)\}", tex):
        if label in index:
            marker = r"\label{" + label + "}"
            entries = "".join(r"\index{" + term + "}" for term in index.pop(label))
            tex = tex.replace(marker, marker + entries)
    for anchor, figure in figures:
        marker = r"\label{" + anchor + "}"
        if tex.count(marker) != 1:
            raise ValueError(f"{name}: expected label {anchor}")
        tex = tex.replace(marker, marker + "\n\\input{figures/" + figure + "}")
    (OUT / f"{name}.tex").write_text(tex)


chapter("start", ".")
chapter("theory", "docs/Theory", split=True, figures=[
    ("spin-and-charge-on-a-single-level", "atom")])
chapter("algorithms", "docs/Algorithms", split=True)
chapter("methods", "docs/Methods", figures=[("finding-enhanced-symmetry", "hund")])
chapter("research", "docs/Research", split=True)
chapter("laboratory", "docs/Laboratory")
chapter("reference", "docs/Reference")
chapter("nrg", "docs/NRG")
chapter("Foundations", "Examples/Foundations")
chapter("Orbitals", "Examples/Orbitals", figures=[("what-splits-in-the-atom", "orbitals")])
chapter("Andreev", "Examples/Andreev")
chapter("Correlators", "Examples/Correlators")
figures = {
    "ParallelDots": [("a-continuous-charge-or-a-reflection", "contacts")],
    "Anisotropy": [("polarized-lines", "polarization")],
    "TwoIslands": [("resolving-an-avoided-crossing", "crossing")],
}
for script in sorted((ROOT / "Examples").glob("*/*.wl")):
    chapter(script.stem, script.parent, figures=figures.get(script.stem, ()))
if index:
    raise ValueError(f"Unmatched index locations: {list(index)}")

subprocess.run(["latexmk", "-lualatex", "-halt-on-error", "-interaction=nonstopmode",
                "-file-line-error", "autosym-manual.tex"], cwd=HERE, check=True)
