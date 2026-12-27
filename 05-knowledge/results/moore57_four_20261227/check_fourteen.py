"""Integer inequalities for fourteen extra leaves. Run with python3 -B."""
from check_overlap import cap


def energy(x):
    # Maximum squared layer lengths for total size 56 and x labels.
    whole, remainder = divmod(56, x)
    return whole*x*x + remainder*remainder


def large():
    tested = 0
    for a in range(36, 57):
        for b in range(1, a+1):
            for c in range(1, b+1):
                tested += 1
                if 24*70 > 56*(c-1):
                    continue
                if 40*a > cap(a, b, c)+(56-b)*(56-c):
                    continue
                assert (71-c)*max(0, a+b-71) > 168+14*min(56, 127-2*c)
    print("36..56 profiles", tested, "survivors 0")


def lower(a, u, h):
    # The sets A, H and a maximizing singleton give three guaranteed levels.
    levels = [(a, 0), (h, 1), (1, u)]
    total = 40*a + h-1+u + 8*(71-a)
    for s in range(1, 3*u+1):
        size = max(i+j+k-2 for i, x in levels for j, y in levels
                   for k, z in levels if x+y+z >= s)
        if s == 1:
            size = max(size, h+2*a)  # H + (A-A)
        if s <= u:
            size = max(size, 1+2*a)  # singleton + (A-A)
        total += max(0, min(71, size)-a)
    return total


def middle():
    survivors = {}
    for a in range(24, 36):
        upper = max(energy(x) for x in range(1, a+1))
        for u in range(1, 17):
            for h in range(1, a+1):
                if (56*h + 8*a-56)*u < 28*a:
                    continue
                t = lower(a, u, h)
                if t <= upper:
                    survivors.setdefault(a, []).append((t, u, h))
    assert set(survivors) == {28, 29}
    assert min(survivors[28])[0] == 1533
    assert survivors[29] == [(1570, 2, 5)]
    assert max(map(energy, range(1, 28))) == 1462
    assert energy(28) == 1568 and energy(29) == 1570
    assert 2*(56*5+54) < 28*29
    assert min(lower(28,u,h) for u in range(1,17) for h in range(1,29) if u*h>=14) == 1542
    assert 40*28+14+8*43+2*(63-28)+2*(40-28) == 1572 > energy(28)
    for a, cases in survivors.items():
        print("a", a, "remaining (u,h) count", len(cases), "least (mass,u,h)", min(cases))
    print("29 fails the multiplicity inequality, 28 needs mass 1572 > 1568")


if __name__ == "__main__":
    large()
    middle()
