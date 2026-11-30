"""Replay the cross-field archive search on the fixed pre-session tree."""
import collections
import hashlib
from pathlib import Path
import random
import re
import subprocess

BASE = "bae228bb43"
SEED = 230053
GROUPS = {
    "Fourier analysis": r"walsh|fourier|bochner",
    "coding theory": r"coset leader|cut code|binary code|hamming distance",
    "convex geometry": r"layer.cake|copositiv|permutohed|order cone",
    "statistical mechanics": r"\bising\b|frustration|spin glass|ground state",
    "network theory": r"max.flow|min.cut|multicommodity|cut condition",
    "finite geometry": r"clebsch|moore graph|petersen|hoffman.singleton",
    "topology": r"two.sheet|double cover|holonomy|monodromy",
    "additive number theory": r"sum.free|sumset|chinese remainder",
    "group representations": r"irreducible representation|monomial representation|character table",
    "matroid theory": r"matroid|cographic|cycle space",
    "dynamics": r"collatz|lyapunov|ergodic",
    "mathematical physics": r"quantum|gauge field|field theory",
}

def main():
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
    paths = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", BASE,
                                     "07-reflections", "05-knowledge/results"], cwd=root, text=True).splitlines()
    docs, nested = [], collections.defaultdict(list)
    for name in paths:
        if not name.endswith(".md"):
            continue
        path = Path(name)
        if len(path.parts) == 2 or (name.startswith("05-knowledge/results/") and len(path.parts) == 3):
            docs.append(name)
        elif name.startswith("05-knowledge/results/") and len(path.parts) == 4:
            nested[path.parent].append(name)
    for files in nested.values():
        docs.append(min(files, key=lambda f: (Path(f).name.lower() != "readme.md", f)))
    rng = random.Random(SEED)
    rng.shuffle(docs)
    # Use blob contents at BASE even if the working checkout has moved.
    req = b"".join((BASE + ":" + name + "\n").encode() for name in docs)
    data = subprocess.check_output(["git", "cat-file", "--batch"], cwd=root, input=req)
    pos = 0
    counts = collections.Counter()
    files_by_group = collections.defaultdict(list)
    regs = {key:re.compile(value, re.I) for key,value in GROUPS.items()}
    for name in docs:
        end = data.index(b"\n", pos)
        size = int(data[pos:end].split()[-1])
        body = data[end+1:end+1+size].decode(errors="replace")
        pos = end+size+2
        for key, rg in regs.items():
            m = rg.search(body)
            if not m:
                continue
            counts[key] += 1
            if len(files_by_group[key]) < 3:
                snippet = " ".join(body[max(0,m.start()-75):m.end()+100].split())
                files_by_group[key].append((name,snippet))
    print("Pre-session revision", BASE, "seed", SEED)
    print("Archive documents", len(docs), "reflections", sum(n.startswith("07-reflections/") for n in docs),
          "session-directory representatives", len(nested), "other top-level results",
          sum(n.startswith("05-knowledge/results/") and len(Path(n).parts)==3 for n in docs))
    print("Shuffled path list SHA256", hashlib.sha256("\n".join(docs).encode()).hexdigest())
    for key in GROUPS:
        print("\n", key, counts[key], sep=" | ")
        for pair in files_by_group[key]:
            print("  ", pair[0], " -- ", pair[1])
if __name__ == "__main__":
    main()
