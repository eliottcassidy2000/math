"""Exact controlled-strip certificate for Rule 30 forced temporal words."""


def certify():
    size = 256
    trans = []
    for z in range(size):
        a = ((2 * z) ^ (z | (z >> 1))) % size
        trans.append((a, a ^ 128) if z < 128 else (a,))

    def step(states, center):
        return frozenset(v ^ center for z in states for v in trans[z])

    reset = frozenset(range(size))
    for _ in range(20):
        reset = step(reset, 1)
    if reset != step(reset, 1):
        raise ValueError("reset is not invariant")

    vertices = [reset]
    ids = {reset: 0}
    edges = []
    for states in vertices:
        row = []
        for center in (0, 1):
            if not center and len({z % 2 for z in states}) != 1:
                row.append(-1)
                continue
            nxt = step(states, center)
            if nxt not in ids:
                ids[nxt] = len(vertices)
                vertices.append(nxt)
            row.append(ids[nxt])
        edges.append(row)

    if len(edges) != 154316:
        raise ValueError("unexpected graph size")
    v = [1] + [0] * len(edges)  # last coordinate is the dead state
    for _ in range(109):
        v = [v[i] + v[j] for i, j in edges] + [0]
    if v[0] != 42138644399603327740:
        raise ValueError("unexpected path count")
    if any(50 * (v[i] + v[j]) < 79 * v[r] for r, (i, j) in enumerate(edges)):
        raise ValueError("growth certificate")
    print(len(edges), v[0], "growth >= 79/50")


if __name__ == "__main__":
    certify()
