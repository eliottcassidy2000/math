"""Scan locally available Git history, counting paths at a specified tip separately."""
import argparse
from collections import Counter, defaultdict
from itertools import permutations
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


NUMBERS = (b"15", b"112", b"113")
LEFT = rb"(?<![A-Za-z0-9])"
RIGHT = rb"(?![A-Za-z0-9])"
SEPARATOR = rb"(?:[\s,;:/_|()\[\]{}+=*\x5c\x2d]|\xe2\x80[\x90-\x95]|\xe2\x88\x92){1,28}"
TOKEN = {n: re.compile(LEFT + n + RIGHT) for n in NUMBERS}
TRIPLE = re.compile(rb"\b(?:" + b"|".join(SEPARATOR.join(p) for p in permutations(NUMBERS)) + rb")\b")
SQUARE = re.compile(rb"(?:15|112|113)\s*(?:\^\s*\{?2\}?|\*\*\s*2|\xc2\xb2)")
MAX_BYTES = 16 * 1024**2


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("repo", type=Path)
    ap.add_argument("revision")
    ap.add_argument("receipt", type=Path)
    ap.add_argument("--alternates", help="Existing Git object directories, separated by os.pathsep")
    args = ap.parse_args()
    env = dict(os.environ, GIT_NO_LAZY_FETCH="1")
    if args.alternates:
        env["GIT_ALTERNATE_OBJECT_DIRECTORIES"] = args.alternates

    def git(*cmd, **kwargs):
        return subprocess.check_output(["git", "-C", str(args.repo), *cmd], env=env, **kwargs)

    tip = git("rev-parse", args.revision).strip().decode()
    head_paths = defaultdict(list)
    for row in git("ls-tree", "-rz", tip).split(b"\0"):
        if row:
            info, name = row.split(b"\t", 1)
            _, kind, sha = info.split()
            if kind == b"blob":
                head_paths[sha].append(os.fsdecode(name))
    names = {}
    missing = 0
    for row in git("rev-list", "--objects", "--missing=print", tip).splitlines():
        sha, _, name = row.partition(b" ")
        if sha.startswith(b"?"):
            missing += 1
        elif name:
            names[sha] = os.fsdecode(name)
    candidates = list(names.keys() | head_paths.keys())
    headers = git("cat-file", "--batch-check=%(objectname) %(objecttype) %(objectsize)",
                  input=b"\n".join(candidates) + b"\n")
    eligible, omitted = [], Counter()
    for row in headers.splitlines():
        cells = row.split()
        if len(cells) == 2:
            omitted["unavailable"] += 1
        elif cells[1] == b"blob":
            if int(cells[2]) <= MAX_BYTES:
                eligible.append(cells[0])
            else:
                omitted["oversize"] += 1
    hist, head = Counter(), Counter()
    matches, historic = {}, []
    # Process each distinct blob once, with bounded memory and no worktree write.
    with tempfile.TemporaryFile() as requests:
        requests.write(b"\n".join(sorted(eligible)) + b"\n")
        requests.seek(0)
        with subprocess.Popen(["git", "-C", str(args.repo), "cat-file", "--batch"],
                              stdin=requests, stdout=subprocess.PIPE, env=env) as proc:
            for header in proc.stdout:
                sha, kind, size = header.split()
                assert kind == b"blob"
                data = proc.stdout.read(int(size))
                assert proc.stdout.read(1) == b"\n"
                if b"\0" in data[:8192]:
                    omitted["binary"] += 1
                    continue
                keys = ["text"]
                for n in NUMBERS:
                    if n in data and TOKEN[n].search(data):
                        keys.append(n.decode())
                if len(keys) == 4:
                    keys.append("all_three_somewhere")
                    # Search only windows near 113. Include displayed square identities.
                    finds = []
                    for hit in TOKEN[b"113"].finditer(data):
                        start, end = max(0, hit.start()-90), min(len(data), hit.end()+90)
                        near = data[start:end]
                        if b"15" not in near or b"112" not in near:
                            continue
                        for m in TRIPLE.finditer(near):
                            if start+m.start() <= hit.start() < start+m.end():
                                finds.append((start+m.start(), "list"))
                        sq = list(SQUARE.finditer(near))
                        for a,b,c in zip(sq,sq[1:],sq[2:]):
                            if {re.match(rb"\d+", x[0])[0] for x in (a,b,c)} == set(NUMBERS):
                                if b"=" in near[a.start():c.end()] and b"+" in near[a.start():c.end()]:
                                    finds.append((start+a.start(), "squares"))
                        if finds:
                            break
                    if finds:
                        pos, form = min(finds)
                        keys.append("triple_pattern")
                        entry = [data.count(b"\n", 0, pos)+1, form]
                        for name in head_paths[sha]:
                            matches[name] = entry
                        if not head_paths[sha]:
                            historic.append([names.get(sha),sha.decode(),*entry])
                hist.update(keys)
                for key in keys:
                    head[key] += len(head_paths[sha])
            if proc.wait():
                raise RuntimeError("git cat-file failed")
    result = dict(tip=tip, shallow=git("rev-parse","--is-shallow-repository").strip()==b"true",
                  head_blob_paths=sum(map(len,head_paths.values())), reachability_missing=missing,
                  excluded_unique_blobs=omitted, head_path_counts=head,
                  historical_unique_blob_counts=hist, head_literal_paths=matches,
                  historical_only_literals=historic)
    args.receipt.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(tip, "head", head, "historical", hist, "omitted", omitted, "missing", missing, flush=True)


if __name__ == "__main__":
    main()
