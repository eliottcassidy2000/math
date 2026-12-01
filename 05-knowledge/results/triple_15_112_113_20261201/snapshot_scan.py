"""Count digit-bounded literals and short triple forms in one Git snapshot."""
import argparse
from collections import defaultdict
from itertools import permutations
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from threading import Thread


LIMIT = 32 * 1024**2
NUMBERS = (b"15", b"112", b"113")
LITERALS = [re.compile(rb"(?<![0-9])" + n + rb"(?![0-9])") for n in NUMBERS]
SEP = rb"(?:[ \t\\,:;|+\-=(){}\[\]/\xe2\x80\x90-\x94]{1,14}|[ \t]{0,2}(?:\^\{?2\}?|\*\*2|\xc2\xb2)[ \t]*[+=,][ \t]*)"
TRIPLE = re.compile(rb"(?<![0-9])(?:" + b"|".join(SEP.join(p) for p in permutations(NUMBERS)) + rb")(?![0-9])")


def archive_blobs(stream):
    with tarfile.open(fileobj=stream, mode="r|*") as archive:
        for entry in archive:
            if entry.isfile():
                body = archive.extractfile(entry).read() if entry.size <= LIMIT else None
                yield [entry.name], body


def git_blobs(repo, revision):
    cmd = ["git", "-C", str(repo)]
    tree = subprocess.check_output(cmd + ["ls-tree", "-rz", revision])
    paths = defaultdict(list)
    for entry in filter(None, tree.split(b"\0")):
        header, name = entry.split(b"\t", 1)
        mode, kind, oid = header.split()
        if kind == b"blob" and mode in {b"100644", b"100755"}:
            paths[oid].append(name.decode(errors="surrogateescape"))
    with subprocess.Popen(cmd + ["cat-file", "--batch"], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        def send_ids():
            with proc.stdin as requests:
                requests.write(b"\n".join(paths) + (b"\n" if paths else b""))

        sender = Thread(target=send_ids)
        sender.start()
        for oid, names in paths.items():
            header = proc.stdout.readline().split()
            if len(header) != 3 or header[:2] != [oid, b"blob"]:
                raise RuntimeError(f"Could not read Git object {oid.decode()}")
            size = int(header[2])
            if size > LIMIT:
                remaining = size
                while remaining:
                    chunk = proc.stdout.read(min(remaining, 1024**2))
                    if not chunk:
                        raise EOFError("Incomplete Git object")
                    remaining -= len(chunk)
                body = None
            else:
                body = proc.stdout.read(size)
            if proc.stdout.read(1) != b"\n":
                raise EOFError("Missing Git object terminator")
            yield names, body
        sender.join()
        if proc.wait() != 0:
            raise RuntimeError("git cat-file did not complete")


def scan(blobs, show_paths):
    files = text = oversize = non_utf8 = triple = 0
    counts = dict.fromkeys([x.decode() for x in NUMBERS], 0)
    candidates = []
    for names, body in blobs:
        n = len(names)
        files += n
        if body is None:
            oversize += n
            continue
        if b"\0" in body:
            continue
        try:
            body.decode("utf-8")
        except UnicodeDecodeError:
            non_utf8 += n
            continue
        text += n
        present = []
        for token, matcher in zip(NUMBERS, LITERALS):
            found = token in body and matcher.search(body) is not None
            present.append(found)
            if found:
                counts[token.decode()] += n
        if all(present) and TRIPLE.search(body):
            triple += n
            if show_paths:
                candidates.extend(names)
    result = dict(regular_files=files, text_files=text, oversized=oversize,
                  non_utf8_without_nul=non_utf8, literal_files=counts, triple_files=triple)
    if show_paths:
        result["candidate_paths"] = sorted(candidates)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--git", type=Path, help="local Git repository; otherwise read a tar archive on stdin")
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--paths", action="store_true", help="list triple candidates for contextual review")
    args = parser.parse_args()
    source = git_blobs(args.git, args.revision) if args.git else archive_blobs(sys.stdin.buffer)
    print(json.dumps(scan(source, args.paths), indent=2))
