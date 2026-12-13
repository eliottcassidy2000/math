"""Invert the three-color photograph as nonnegative half-gaps, then apply small prime tests."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import accumulate, combinations
from math import isqrt, prod
from pathlib import Path

PALETTE = Path(__file__).with_name("gilbreath_photo_palette.txt")
WIDTH, HEIGHT = 159, 50


def read_palette(image):
    if image is None:
        return PALETTE.read_text().splitlines()
    from PIL import Image
    with Image.open(image) as source:
        pixels = source.convert("RGB")
        assert pixels.size == (1862, 585)
        rows = []
        for t in range(HEIGHT):
            row = []
            for j in range(WIDTH):
                red, green, _ = pixels.getpixel((round(18 + 11.61*j), round(8 + 11.61*t)))
                row.append("+" if red-green > 55 else "0" if green < 128 else "1")
            rows.append("".join(row))
    assert rows == PALETTE.read_text().splitlines()
    return rows


def parity_passes(rows):
    flat = "".join(rows)
    known = {i:int(c) for i,c in enumerate(flat) if c != "+"}
    faces = [(i,i+1,i+WIDTH) for i in range(len(flat)-WIDTH) if i % WIDTH < WIDTH-1]
    rounds = []
    while True:
        new = {}
        for face in faces:
            missing = [p for p in face if p not in known]
            if len(missing) == 1:
                site = missing[0]
                value = sum(known[p] for p in face if p != site) % 2
                assert new.get(site,value) == value
                new[site] = value
        if not new:
            break
        known.update(new)
        rounds.append(len(new))
    assert len(known) == WIDTH*HEIGHT
    return rounds


def prepare_domains(rows):
    flat = "".join(rows)
    assert len(rows) == HEIGHT and all(len(row) == WIDTH for row in rows)
    faces = []
    for i in range((HEIGHT-1)*WIDTH):
        if i % WIDTH == WIDTH-1:
            continue
        triangle = (i, i+1, i+WIDTH)
        if any(flat[cell] == "+" for cell in triangle):
            faces.append(triangle)
        else:
            assert abs(int(flat[i])-int(flat[i+1])) == int(flat[i+WIDTH])
    upper = [float("inf") if char == "+" else int(char) for char in flat]
    changed = True
    while changed:
        changed = False
        for i, j, k in faces:
            for a, b, c in ((i, j, k), (j, i, k), (k, i, j)):
                bound = upper[b] + upper[c]
                if bound < upper[a]:
                    upper[a] = bound
                    changed = True
    assert max(upper) == 25  # Derived from triangle inequalities, no imposed height cutoff.
    domains = {i: set(range(2, upper[i]+1)) if c == "+" else {int(c)}
               for i, c in enumerate(flat)}
    assert propagate(domains, faces)
    return domains, faces


def propagate(domains, faces):
    changed = True
    while changed:
        changed = False
        for face in faces:
            x, y, z = face
            allowed = [(a, b, abs(a-b)) for a in domains[x] for b in domains[y]
                       if abs(a-b) in domains[z]]
            if not allowed:
                return False
            for k, site in enumerate(face):
                possible = {triple[k] for triple in allowed}
                if possible != domains[site]:
                    domains[site] = possible
                    changed = True
    return True


def enumerate_component(domains, faces):
    if not propagate(domains, faces):
        return
    options = [i for i, d in domains.items() if len(d) > 1]
    if not options:
        yield {i: next(iter(d)) for i, d in domains.items()}
        return
    i = min(options, key=lambda k: len(domains[k]))
    for value in domains[i]:
        yield from enumerate_component(domains | {i: {value}}, faces)


def components(domains, faces):
    remaining = {i for i, d in domains.items() if len(d) > 1}
    graph = {i: set() for i in remaining}
    for face in faces:
        members = set(face) & remaining
        for i in members:
            graph[i].update(members - {i})
    while remaining:
        group, stack = set(), [min(remaining)]
        while stack:
            i = stack.pop()
            if i not in group:
                group.add(i)
                stack.extend(graph[i]-group)
        remaining -= group
        local = [f for f in faces if group.intersection(f)]
        data = {i: domains[i] for f in local for i in f}
        yield group, list(enumerate_component(data, local))


def gap_blocks(domains, groups):
    result = []
    start = 0
    for group, solutions in groups:
        sites = sorted(i for i in group if i < WIDTH)
        if not sites:
            continue
        assert sites == list(range(sites[0], sites[-1]+1))
        if start < sites[0]:
            result.append([tuple(next(iter(domains[i])) for i in range(start, sites[0]))])
        result.append(sorted({tuple(sol[i] for i in sites) for sol in solutions}))
        start = sites[-1]+1
    if start < WIDTH:
        result.append([tuple(next(iter(domains[i])) for i in range(start, WIDTH))])
    return result


def sieve_paths(blocks, primes):
    # The final position and the number of partial paths ending there suffice.
    states = {3: 1}
    for alternatives in blocks:
        updated = Counter()
        for word in alternatives:
            for start, multiplicity in states.items():
                x = start
                for half_gap in word:
                    x += 2*half_gap
                    if any(x != p and x % p == 0 for p in primes):
                        break
                else:
                    updated[x] += multiplicity
        states = updated
    return states


def minimum_top_probes(groups, true_gaps):
    probes = []
    for group, solutions in groups:
        sites = sorted(i for i in group if i < WIDTH)
        if not sites:
            continue
        supports = {sum(1 << j for j,i in enumerate(sites) if sol[i] != true_gaps[i])
                    for sol in solutions}
        assert 0 in supports
        minimal = []
        for mask in sorted(supports-{0}, key=int.bit_count):
            if not any(old & mask == old for old in minimal):
                minimal.append(mask)
        for size in range(len(sites)+1):
            candidate = next((choice for choice in combinations(range(len(sites)),size)
                              if all(mask & sum(1 << i for i in choice) for mask in minimal)), None)
            if candidate is not None:
                probes.extend(sites[i] for i in candidate)
                break
    return probes


def seven_failures(blocks):
    walks = [(3,)]
    for alternatives in blocks:
        next_walks = []
        for walk in walks:
            for word in alternatives:
                tail = tuple(accumulate((2*v for v in word), initial=walk[-1]))[1:]
                if all(v == p or v % p for v in tail for p in (3,5)):
                    next_walks.append(walk + tail)
        walks = next_walks
    return sorted((walk[-1], [i for i,v in enumerate(walk) if v != 7 and v % 7 == 0])
                  for walk in walks)


def verify_against_primes(rows):
    primes = [n for n in range(3, 2000, 2) if all(n % k for k in range(2, isqrt(n)+1))]
    gaps = [(b-a)//2 for a,b in zip(primes, primes[1:])]
    assert primes[159] == 947
    top = gaps[:WIDTH]
    for expected in rows:
        assert "".join(str(v) if v < 2 else "+" for v in gaps[:WIDTH]) == expected
        gaps = [abs(a-b) for a,b in zip(gaps,gaps[1:])]
    return top


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--image", type=Path, help="optionally resample the original color PNG")
    args = parser.parse_args()
    rows = read_palette(args.image)
    print("Palette SHA-256:", sha256(("\n".join(rows)+"\n").encode()).hexdigest())
    assert parity_passes(rows) == [130,97,83,55,42,29,22,16,9,10,3,3,3,2,1]
    domains, faces = prepare_domains(rows)
    groups = list(components(domains, faces))
    blocks = gap_blocks(domains, groups)
    sizes = [len(s) for _, s in groups]
    assert sizes == [3, 2, 2, 34, 3, 7, 6921, 44, 4]
    assert sum(len(d) == 1 for d in domains.values()) == 7892
    assert prod(sizes) == 10436646528
    assert prod(map(len, blocks)) == 2609161632
    print("Independent component sizes:", sizes)
    expected = {():2609161632, (3,):70, (5,):3420, (7,):11832,
                (3,5):4, (3,7):10, (5,7):8, (3,5,7):1}
    for wheel, count in expected.items():
        states = sieve_paths(blocks,wheel)
        assert sum(states.values()) == count
        if not wheel:
            assert len(states) == 192 and states[947] == 17614
            assert sum(n for x,n in states.items() if (x-947) % 105 == 0) == 36283475
        if len(wheel) == 3:
            assert states == {947:1}
        print(wheel, count)
    failures = seven_failures(blocks)
    assert failures == [(947, []), (959, [159]), (959, [159]), (1139, [157])]
    print("All multiple-of-seven witnesses after the 3 and 5 tests:", failures)
    top = verify_against_primes(rows)  # Independent of the preceding decoder.
    probes = minimum_top_probes(groups, top)
    assert len(probes) == 15
    print("Minimum top-row readings identifying the actual row:", probes)


if __name__ == "__main__":
    main()
