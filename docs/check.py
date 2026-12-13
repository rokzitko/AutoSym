"""Reproduce the README sessions and the checked script excerpts."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "Examples"
STUDIES = sorted(EXAMPLES.glob("*/*.wl"))
MARKER = "<!-- calculation -->"
END = "<!-- end calculation -->"


def kernel(code):
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "session.wl"
        path.write_text(code + '\nWriteString["stdout", "END-SESSION\\n"];\n')
        result = subprocess.run([os.environ.get("MATH", "math"), "-noinit", "-noprompt",
                                 "-script", path], cwd=ROOT, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    lines = [s for s in result.stdout.splitlines() if not s.startswith('"sneg ')]
    if result.returncode or not lines or lines[-1] != "END-SESSION" or "::" in result.stdout:
        raise SystemExit(result.stdout or "Kernel did not finish")
    return "\n".join(lines[:-1]).strip()


def study(script, update):
    name = script.stem
    print(name, flush=True)
    source = script.read_text()
    body, checks = source.split("(* Checks *)")
    if "require[" not in checks:
        raise ValueError(f"No assertions in {script}")
    output = kernel(f'Get[{json.dumps(str(script))}];')
    if not output:
        raise ValueError(f"No results in {script}")
    body = body.split("\n", 1)[1].strip()
    page = script.with_name("README.md")
    before, rest = page.read_text().split(MARKER)
    old, after = rest.split(END)
    text = f"""

Run [`{name}.wl`]({name}.wl) from the repository root:

```sh
math -noinit -noprompt -script Examples/{name}/{name}.wl
```

For interactive use, evaluate `Get["Examples/Study.wl"]` first in a fresh kernel.

```wl
{body}
```

```text
{output}
```

"""
    if old != text:
        if not update:
            raise SystemExit(f"{page} differs from {script}; review with --update")
        page.write_text(before + MARKER + text + END + after)


def session(page, solver):
    print(page.relative_to(ROOT), flush=True)
    blocks = re.findall(r"^```wl\n(.*?)^```", page.read_text(), re.M | re.S)
    if not blocks:
        raise ValueError(page)
    nrg = page.parent.name == "NRG"
    if nrg and not solver:
        blocks = blocks[:2]  # construct and inspect the ISO seed
    code = "\n".join(blocks)
    # A standalone output comment follows its expression; continuation
    # lines are indented. Preserve the order of top-level input expressions.
    pattern = r"^(\S[^\n]*(?:\n[ \t]+[^\n]*)*)\n\(\* (.*?) \*\)"
    code, count = re.subn(pattern, r"verifyOutput[\1,\n  \2];", code, flags=re.M | re.S)
    if not count or "\n(* " in code:
        raise ValueError(f"Unmatched expected output in {page}")
    if nrg and solver:
        exe = json.dumps(os.environ.get("NRG_EXECUTABLE", "nrg"))
        code = code.replace('RunProcess[{"nrg"}', 'RunProcess[{' + exe + '}')
        code += '\nScan[DeleteDirectory[#, DeleteContents -> True] &, {run, specRun}];\n'
    kernel('''
verifyOutput[got_, expected_] := If[!TrueQ[got === expected ||
  If[FreeQ[expected, _Real], Simplify[got == expected],
    Max[Abs[got - expected]] < 10^-10]],
  Print["Expected ", InputForm[expected], ", got ", InputForm[got]]; Exit[1]];
''' + code)


def markdown():
    pages = sorted(ROOT.glob("**/README.md"))
    headings = {}
    links = []
    for page in pages:
        text = page.read_text()
        tree = json.loads(subprocess.check_output(
            ["pandoc", "-f", "gfm+tex_math_dollars", "-t", "json", page]))
        headings[page] = set()

        def walk(node):
            if isinstance(node, dict):
                kind = node.get("t")
                if kind == "Header":
                    headings[page].add(node["c"][1][0])
                if kind in ("Link", "Image"):
                    links.append((page, node["c"][-1][0]))
                if kind == "Str" and "$" in node["c"]:
                    raise ValueError(f"Unparsed math at {page}: {node['c']}")
                walk(node.get("c"))
            elif isinstance(node, list):
                for item in node:
                    walk(item)

        walk(tree["blocks"])
        if text.count("```") % 2 or text.count("$$") % 2:
            raise ValueError(f"Unbalanced fences in {page}")
    for page, dest in links:
        if dest.startswith(("https://", "http://")):
            continue
        path, _, anchor = dest.partition("#")
        target = (page.parent / path).resolve() if path else page
        if not target.is_file() or (anchor and anchor not in headings[target]):
            raise ValueError(f"{page}: broken link {dest}")
    public = set(re.findall(r"^(\w+)::usage", (ROOT / "AutoSym.wl").read_text(), re.M))
    missing = {n.lower() for n in public} - headings[ROOT / "docs/Reference/README.md"]
    if missing:
        raise ValueError(f"No reference entries for {missing}")
    print(f"{len(pages)} Markdown pages, {len(links)} links, {len(public)} public functions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true", help="refresh study excerpts and results")
    parser.add_argument("--solver", action="store_true", help="also run NRG Ljubljana")
    parser.add_argument("--only", choices=["markdown", "studies", "sessions"])
    args = parser.parse_args()
    if args.only in (None, "studies"):
        for script in STUDIES:
            study(script, args.update)
    if args.only in (None, "sessions"):
        for path in [".", "Examples/Foundations", "Examples/Orbitals", "Examples/Andreev",
                     "docs/Methods", "docs/Laboratory", "docs/NRG"]:
            session(ROOT / path / "README.md", args.solver)
    if args.only in (None, "markdown"):
        markdown()
