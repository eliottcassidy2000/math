"""Reproduce the 1701 marked triangle search with exact final addresses."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

E = (1 << 60) * ((1 << 61) - 1)
RUNS = [(d, hand, cross) for d in range(3) for hand in range(2)
        for cross in range(2 if d == 2 else 1)]


def height_at(state, x):
    h, e, u, g = state
    while x:
        b = x & 1
        h, e, u = h + b * (u - e), b * g, 2 * u - b * g
        x >>= 1
    return h


def evaluate(data):
    hand, cross, mask, second, root, c, d, parity, sign, *states = data
    a, b = states[:4], states[4:]
    h, e, u, g = a
    k, f, t, z = b
    targets = (E - sign, E + sign)
    rhs = z * (targets[0] - h + e * parity) - g * (targets[1] - k + f * parity)
    x, r = divmod(rhs, z * u - g * t)
    assert r == 0 and x >= 0 and x % 2 == parity
    heights = (height_at(a, x), height_at(b, x))
    print("candidate", (hand, cross, mask, second, root, c, d), x, heights)
    return int(heights == targets)


def replay(outputs):
    totals = [[0] * 5 for _ in range(3)]
    hits = 0
    for args, result in zip(RUNS, outputs):
        for line in result.splitlines():
            label, *fields = line.split()
            numbers = list(map(int, fields))
            if label == "address":
                hits += evaluate(numbers)
            elif label == "totals":
                assert tuple(numbers[:3]) == args
                row = totals[args[0]]
                for j, count in enumerate(numbers[3:]):
                    row[j] += count
            else:
                raise ValueError(line)
    for d, row in enumerate(totals):
        assert sum(row) == 2 * 12 * (10 + d) * 4 * 1024**d * (2 if d == 2 else 1)
        print("depth", d, *row)
    assert totals == [[904, 56, 0, 0, 0], [1053112, 28128, 104, 0, 0],
                      [2372995864, 42726334, 196904, 2, 0]]
    assert hits == 0


def run(binary):
    def compute(args):
        return subprocess.check_output([binary, *map(str, args)], text=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        replay(pool.map(compute, RUNS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="use an already compiled search engine")
    parser.add_argument("--transcripts", type=Path, help="read roots-DHC.out files")
    options = parser.parse_args()
    if options.transcripts:
        replay((options.transcripts / ("roots-" + "".join(map(str, args)) + ".out")).read_text()
               for args in RUNS)
    elif options.binary:
        run(options.binary.resolve())
    else:
        source = Path(__file__).with_name("roots_cube.cpp")
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp) / "search"
            subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                            str(source), "-o", str(binary)], check=True)
            run(binary)
