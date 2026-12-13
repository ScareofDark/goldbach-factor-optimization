"""Validate the public papers and regenerate the review index."""
import argparse
from graphlib import TopologicalSorter
from hashlib import sha256
import json
from pathlib import Path
import re

import yaml

ROOT = Path(__file__).resolve().parents[1]
CLAIM = re.compile(r"\\begin\{(theorem|lemma|proposition|corollary)\}.*?\\end\{\1\}", re.S)
BIB = re.compile(r"\\bibitem\{([^}]+)\}(.*?)(?=\\bibitem|\\end\{thebibliography\})", re.S)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    return (ROOT / path).read_text(encoding="utf8")


def downstream(graph, seeds):
    seen = set(seeds)
    for node in TopologicalSorter(graph).static_order():
        if seen.intersection(graph[node]):
            seen.add(node)
    return sorted(seen)


def validate(write=False, impact=None):
    db = json.loads(read("references/claims.json"))
    authors = [a["name"] for a in yaml.safe_load(read("CITATION.cff"))["authors"]]
    graph, outputs, changes = {}, {}, []
    index = ["# Claim register", "", "Each ID follows a statement across revisions. The printed number follows the PDF.",
             "Arrows run from inputs to consequences. These are manually recorded proof dependencies, not a formal proof graph.",
             "", "| Paper | Statements | Awaiting review |", "|---|---:|---:|"]
    bibliography = []
    require(set(db) == {p.parent.name for p in (ROOT / "papers").glob("*/main.tex")}, "Paper inventory mismatch")
    for name, paper in db.items():
        folder = Path("papers") / name
        text = read(folder / "main.tex")
        code = paper["code"]
        byline = re.search(r"\\author\{([^}]+)\}", text)[1]
        require(re.split(r"\s*\\quad\s*|\\\\\[4pt\]", byline) == authors, f"{name}: byline vs citation")
        pdf = (ROOT / folder / "paper.pdf").read_bytes()
        require(pdf.startswith(b"%PDF-") and b"%%EOF" in pdf[-1024:], f"{name}: malformed PDF")
        scripts = {}
        for task, paths in paper["tasks"].items():
            require(task in {"verify", "finite", "audit"}, f"Unknown task {task}")
            for path in paths:
                require((ROOT / folder / path).is_file(), f"Missing {path}")
                scripts[Path(path).name] = path
        for script in re.findall(r"[\w]+\.py", text.replace(r"\_", "_")):
            require(script in scripts, f"{name}: undocumented script {script}")
        bib = BIB.findall(text)
        keys = {k for k, _ in bib}
        require(len(keys) == len(bib), f"{name}: duplicate bibliography key")
        for group in re.findall(r"\\cite(?:\[[^]]*\])?\{([^}]+)\}", text):
            require({k.strip() for k in group.split(",")} <= keys, f"{name}: missing citation {group}")
        refs = []
        for key, raw in bib:
            entry = "@misc{" + code + "-" + key + ",\n  howpublished = {" + " ".join(raw.split()) + "}\n}"
            refs.append(entry)
        outputs[folder / "references.bib"] = "\n\n".join(refs)
        bibliography.extend(refs)
        rows = ["# " + paper["title"], "", "[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)",
                "", "Evidence links cover selected calculations only. A dash means no entry is recorded.",
                "", "| ID | PDF | Statement | Uses | External keys | Checks | Human review |",
                "|---|---|---|---|---|---|---|"]
        chart = ["", "## Dependencies", "", "~~~mermaid", "flowchart LR"]
        found = list(CLAIM.finditer(text))
        require(len(found) == len(paper["claims"]) == len(re.findall(r"\\begin\{(?:theorem|lemma|proposition|corollary)\}",text)), f"{name}: statement count mismatch")
        for number, (m, claim) in enumerate(zip(found, paper["claims"]), 1):
            key = claim["id"]
            require(re.fullmatch(code + "-" + m[1][0].upper() + r"\d{2,}", key)
                    and key not in graph and m[1] == claim["kind"], f"Invalid or duplicate ID {key}")
            graph[key] = claim["depends"]
            if sha256(m[0].encode()).hexdigest() != claim["statement_sha256"]:
                changes.append(key)
            require(set(claim["references"]) <= keys, f"{key}: unknown reference")
            require(claim["review"] in ("pending", "disputed", "reviewed"), f"{key}: invalid review")
            if claim["review"] != "pending":
                require(read(Path("reviews") / key / "decision.md").strip(), f"{key}: no review decision")
            start = text.count("\n", 0, m.start()) + 1
            links = ", ".join(f"[{s}]({scripts[s]})" for s in claim["checks"])
            columns = [f"[{key}](main.tex#L{start})", m[1].title()+" "+str(number), claim["title"],
                       ", ".join(graph[key]), ", ".join(claim["references"]), links, claim["review"]]
            rows.append("| " + " | ".join(c or "—" for c in columns) + " |")
            node = key.replace("-", "_")
            chart.append(f'  {node}["{key}"]')
            for dep in graph[key]:
                chart.append(f'  {dep.replace("-", "_")} --> {node}')
        outputs[folder / "PROOF_STATUS.md"] = "\n".join(rows + chart + ["~~~"])
        pending = sum(c["review"] == "pending" for c in paper["claims"])
        index.append(f'| [{paper["title"]}](../papers/{name}/PROOF_STATUS.md) | {len(found)} | {pending} |')
    require(not set().union(*graph.values()).difference(graph), "Unknown prerequisite ID")
    list(TopologicalSorter(graph).static_order())
    if changes:
        raise ValueError("Statement changes: " + str(changes) + ". Recheck " + str(downstream(graph, changes)))
    if impact:
        require(impact in graph, f"Unknown ID {impact}")
        print("Recheck:", ", ".join(downstream(graph, [impact])))
    outputs[Path("references/README.md")] = "\n".join(index + ["", "## How to read this register", "",
        "T = theorem, L = lemma, P = proposition, C = corollary. IDs are local to the paper prefix. Review status is independent of all executable checks.",
        "", "The [registry](claims.json) records selected direct inputs. Citation keys are local to each paper. The [combined BibTeX export](REFERENCES.bib) prefixes each key with the paper code. Entries preserve the inline LaTeX citation text, including grouped references. The manuscripts use inline bibliographies.",
        "", "Run `uv run --frozen python scripts/registry.py --impact IC-T01` to list recorded consequences. Proof edits outside statement environments require manual impact assessment. See [review instructions](../reviews/README.md)."])
    outputs[Path("references/REFERENCES.bib")] = "\n\n".join(bibliography)
    for path, value in outputs.items():
        if write:
            (ROOT / path).write_text(value + "\n", encoding="utf8")
        require(read(path) == value + "\n", f"Stale {path}, run registry.py --write")
    for path in ROOT.rglob("*.md"):
        if any(p.startswith(".") or p == "build" for p in path.relative_to(ROOT).parts):
            continue
        for link in re.findall(r"\]\(([^)\n]+)\)", read(path)):
            target = link.split("#", 1)[0]
            if target and "://" not in target:
                require((path.parent / target).exists(), f"Broken link in {path.name}: {target}")
    print(f"{len(db)} papers, {len(graph)} statements, {len(bibliography)} bibliography entries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--impact")
    validate(**vars(parser.parse_args()))
