from math import isqrt


def tetra(x):
    return x * (x * x - 1) // 6


def witness(h):
    low = isqrt(h)
    for a in range(low, low + 91):
        c = h - a*a
        x = (-a-2*c-2, a-2*c-2, c-1, -3*c-1, 0)
        y = (-a-2*c-1, a-2*c-1, c, -3*c-2, -2)
        if len(set(x+y)) == 10:
            t = 2 - min(x+y)
            return tuple(z+t for z in x), tuple(z+t for z in y)
    raise AssertionError(h)


def check(h):
    x,y = witness(h)
    assert min(x+y) == 2 and len(set(x+y)) == 10
    assert tuple(v-u for u,v in zip(x,y)) == (1,1,1,-1,-2)
    for power in (1,2):
        assert sum(v**power for v in x) == sum(v**power for v in y)
    lo, hi = (sum(map(tetra, z)) for z in (x, y))
    assert hi-lo == h
    return x, y, lo, hi


if __name__ == "__main__":
    for h in range(1, 100_001):
        check(h)
    for h in (1,2,7,23,26,49,97,1009,10**12+39,10**30+57):
        print(h, *check(h))

    for j in range(1, 101):
        u = 2**j
        assert 2*tetra(4*u) + tetra(2*u-1) + tetra(2*u+1) + 1 == 6*2**(3*j+2)+1
