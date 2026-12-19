"""Build papers and record distinct classes of evidence. Run from any directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
DB = json.loads(Path("references/claims.json").read_text(encoding="utf8"))
OUT = Path("build")
TASKS = ("integrity", "verify", "finite", "audit", "build")


def run(cmd, cwd, log):
    with log.open("ab") as f:
        result = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if result.returncode:
        print(log.read_text(encoding="utf8", errors="replace")[-2000:])
        raise RuntimeError(f"{cmd[0]} exited {result.returncode}, see {log}")


def compile_tex(folder, dest, log, source="main.tex", output="paper.pdf"):
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copyfile(folder / source, Path(tmp) / "main.tex")
        for _ in range(3):
            run(["pdflatex", "-no-shell-escape", "-halt-on-error",
                 "-interaction=nonstopmode", "main.tex"], tmp, log)
        info = (Path(tmp) / "main.log").read_text(errors="replace")
        if re.search(r"undefined (references|citations)|multiply defined|Rerun to get", info, re.I):
            raise RuntimeError(f"Unresolved LaTeX references in {folder}")
        shutil.copyfile(Path(tmp) / "main.pdf", dest / output)


def execute(task, names, output):
    dest = output / task
    dest.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in (["repository"] if task == "integrity" else names):
        folder = Path("papers") / name
        jobs = [task] if task in ("build", "integrity") else DB[name]["tasks"].get(task, [])
        if not jobs:
            rows.append((name, "no registered check", "N/A"))
        for job in jobs:
            work = dest / name
            work.mkdir(exist_ok=True)
            log = work / (Path(job).stem + ".txt")
            log.write_bytes(b"")
            try:
                if task == "build":
                    compile_tex(folder, work, log)
                    if (folder / "supplement.tex").is_file():
                        compile_tex(folder, work, log, "supplement.tex", "supplement.pdf")
                elif task == "integrity":
                    run([sys.executable, "-B", "scripts/registry.py"], ROOT, log)
                    run([sys.executable, "-B", "scripts/test_registry.py"], ROOT, log)
                    print(log.read_text(encoding="utf8"))
                else:
                    run([sys.executable, "-B", Path(job).name], folder / Path(job).parent, log)
                state = "OK"
            except Exception as exc:
                print(exc)
                state = "FAILED"
            rows.append((name, f"[{job}]({name}/{log.name})", state))
    if task == "finite" and len(names) == len(DB):
        log = dest / "research.txt"
        log.write_bytes(b"")
        try:
            run([sys.executable, "-B", "research/verify.py"], ROOT, log)
            state = "OK"
        except Exception as exc:
            print(exc)
            state = "FAILED"
        rows.append(("research", "[portable checks](research.txt)", state))
    status = "FAILED" if any(r[-1] == "FAILED" for r in rows) else (
        "OK" if any(r[-1] == "OK" for r in rows) else "N/A")
    print(task, status, flush=True)
    lines = [f"# {task} · {status}", "", "| Scope | Operation | Result |", "|---|---|---|"]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    (dest / "report.md").write_text("\n".join(lines) + "\n", encoding="utf8")
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=TASKS + ("check", "report"))
    parser.add_argument("--paper", choices=DB)
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        parser.error("Disable Python optimization so assertions run.")
    names = [args.paper] if args.paper else list(DB)
    tasks = TASKS if args.command in ("report", "check") else (args.command,)
    output = OUT if not args.paper else OUT / "single" / args.paper
    rows = [(op, execute(op, names, output)) for op in tasks]
    # Single jobs have separate outputs. A full report always runs fresh checks.
    if len(tasks) > 1:
        lines = ["# Reproduction report", "", datetime.now(timezone.utc).isoformat(),
                 "", f"Python {platform.python_version()} on {platform.system()}",
                 "", "Scope: " + (args.paper or "all public manuscripts"),
                 "", "| Task | Outcome |", "|---|---|"]
        lines += [f"| [{t}]({t}/report.md) | {s} |" for t, s in rows]
        lines += ["", "N/A means no registered check. No proof or priority is certified.",
                  "", "## Input fingerprints (SHA-256)", ""]
        for name in names:
            for f in sorted((Path("papers") / name).rglob("*")):
                if f.suffix in (".tex", ".pdf", ".py", ".txt"):
                    lines.append(f"- {f.as_posix()}  {hashlib.sha256(f.read_bytes()).hexdigest()}")
        (output / "report.md").write_text("\n".join(lines)+"\n", encoding="utf8")
        print(output / "report.md")
    return int(any(s == "FAILED" for _, s in rows))


if __name__ == "__main__":
    sys.exit(main())
