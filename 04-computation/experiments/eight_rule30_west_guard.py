"""Exact cost of the free phase in the 64-tick Rule 30 strip."""
from eight_rule30_barrier import DRIVE, max_excess, outputs
from eight_rule30_mask import scalar, step, reset


def check(ok):
    if not ok:
        raise ArithmeticError("failed eastern guard check")


# Index (current bit, next bit), low site first and early tick first.
START = (0x200, 0x100)
WORDS = (0xeee60c00001806e0, 0x02222060001806e0,
         0xeeee018000000030, 0x0222220600003006)
READ = (8, 7, 6, 5, 4, 3, 6)


def shield():
    states = set(range(32))
    for _ in range(9):
        states = {scalar(x, 5, 1, r) for x in states for r in range(2)}
    check(states == set(range(2, 32, 4)))
    check(DRIVE == [0]*9 + [1]*47 + reset(0xaa, 8))
    # Check the entire 12-site state universe, ignoring site 13 compatibility.
    states = set(range(4096))
    for i, c in enumerate(DRIVE):
        if i == 56:
            check(all(s & 255 == 0xaa for s in states))
        states = {step(s, 12, c, r) for s in states for r in range(2)}
    check(all(s & 255 == 0 for s in states))


def cost_vector():
    # Minimum forced errors to reach any state with site 9 black.
    val = [0 if s & 256 else 65 for s in range(8192)]
    edges = []
    for c in range(2):
        row = []
        for s in range(8192):
            y = step(s & 4095, 12, c, s >> 12)
            check(y == scalar(s & 4095, 12, c, s >> 12))
            legal = {step(s, 13, c, r) for r in range(2)}
            row.append((y, int(y not in legal), int(y+4096 not in legal)))
        edges.append(row)
    for c in reversed(DRIVE):
        val = [min(val[y]+u, val[y+4096]+v) for y, u, v in edges[c]]
    result = val[::256]
    check(result == [5, 5, 4, 5, 7, 5, 4, 6, 4, 8, 4, 6, 7, 5, 4, 7,
                     4, 8, 8, 5, 7, 5, 4, 7, 4, 8, 4, 6, 8, 5, 4, 7])
    return result


def block(z, w):
    x = START[z]
    u = WORDS[2*z+w]
    check(u & 1 == 0 and u >> 64 == 0)
    out, visible, cost = [], [], 0
    for i, c in enumerate(DRIVE):
        r, b = u >> i & 1, u >> (i+1) & 1
        if c == 0:
            visible.append(x & 1)
        cost += r and b == (x >> 11)
        y = scalar(x, 12, c, r)
        out.append(outputs(x, y))
        x = y
    check(cost == w*(4+z) and x == START[w])
    check(visible == [0]*8 + [z, 0, 1, 0])
    check([out[t][j] for j, t in enumerate(READ)] == [z]*7)
    return out


def prefix():
    x, out = 1, []
    for t in range(504):
        y = (x << 2) ^ (x | (x << 1))
        out.append(outputs(x >> (t+1), y >> (t+2)))
        x = y
    check(x >> 504 & 1 == 1)
    x = x >> 505 & 4095
    check(x == 0xd00)
    for i in range(8):
        y = scalar(x, 12, 0x88 >> i & 1, 0x37 >> i & 1)
        out.append(outputs(x, y))
        x = y
    check(x == START[1])
    return out


def audit_markers(blocks):
    for j in range(7):
        allowed = [{a[t][j] for a in blocks} for t in range(64)]
        for lag in range(1, 64):
            check(any(allowed[i].isdisjoint(allowed[(i+lag) % 64])
                      for i in range(64)))
    sample = prefix()
    for k in range(16):
        z = 1 - (k//2).bit_count() % 2
        choices = blocks if k % 2 else blocks[2*z:2*z+2]
        for ticks in zip(*choices):
            sample.append([v[0] if len(set(v)) == 1 else 2 for v in zip(*ticks)])
    check(len(sample) == 1536)
    excess = [max_excess(col) for col in zip(*sample)]
    check(excess == [-7, -7, -5, -5, -3, -3, -8])
    return excess


def main():
    shield()
    v = cost_vector()
    blocks = [block(z, w) for z in range(2) for w in range(2)]
    print("minimum costs for next read 1", min(v[::2]), min(v[1::2]))
    print("maximum finite excess", audit_markers(blocks))


if __name__ == "__main__":
    main()
