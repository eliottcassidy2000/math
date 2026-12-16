"""Finite controls for the controlled-strip observation obstruction."""


def check(ok):
    if not ok:
        raise AssertionError()


def step(x, h, left, right=0):
    y = (x << 1 | left) ^ (x | (x >> 1) | (right << (h-1)))
    return y & ((1 << h)-1)


def scalar(x, h, left, right=0):
    a = [left]+[(x >> j) & 1 for j in range(h)]+[right]
    return sum((a[j] ^ (a[j+1] | a[j+2])) << j for j in range(h))


def gates(h):
    counts = [0]*(1 << (h-1))
    for x in range(1 << h):
        for u in range(1 << (h-1)):
            row = [x, x]
            seen = 0
            for j in range(h-1):
                check(((row[0] ^ row[1]) >> (h-1-j)) & 1 == 0)
                seen |= ((row[0] >> (h-1-j)) & 1) << j
                row = [scalar(y, h, (u >> j) & 1, int(i == 1 and j == 0))
                       for i, y in enumerate(row)]
            check(((row[0] ^ row[1]) & 2 != 0) == (seen == 0))
            counts[seen] += 1
    check(set(counts) == {1 << h})


def reset(x, d):
    """Solve one output bit at a time, deepest first."""
    word = []
    for t in range(d):
        z = x
        for a in word+[0]*(d-t):
            z = step(z, d, a)
        word.append((z >> (d-1-t)) & 1)
    return word


def pulse(d, p, extra_white):
    T = 9*((d+1)//2)
    pad = p-(2*d+1+T)
    start = d+1+extra_white
    T += pad-extra_white
    check(pad >= extra_white >= 0)
    target = sum(1 << j for j in range(1,d,2))
    drive = [0]*start+[1]*T+reset(target, d)
    check(len(drive) == p and all(drive != drive[t:]+drive[:t] for t in range(1,p)))
    for choice in (0,1):
        x = 0
        for j in range(start):
            if j < d:
                check((x >> (d-1-j)) & 1 == 0)
            if 0 < j <= d:
                check((x >> (d-j)) & 1 == choice)
            x = scalar(x,d,0,int(j == 0 and choice))
        # The high zeros represent an honest infinite zero extension for T ticks.
        y = x
        for u in range(T):
            right = (y >> d) & 1
            x = scalar(x, d, 1, right)
            y = ((y << 1) | 1) ^ (y | (y >> 1))
            check(x == y % (1 << d))
        check(x == target)
        for a in drive[-d:]:
            x = scalar(x,d,a)
        check(x == 0)
    return drive


def west_check(d, p):
    drive = pulse(d, p, 0)
    center = drive*9
    east = []
    x = 0
    for q in [0,1,1,0,0,1,0,1,1]:
        for j,b in enumerate(drive):
            east.append(x & 1)
            if j == d+1:
                y = x
            right = int(j == 0 and q)
            if d+1 <= j < p-d:
                right = (y >> d) & 1
                y = ((y << 1) | 1) ^ (y | (y >> 1))
            x = step(x,d,b,right)
        check(x == 0)
    cols = [east,center]
    for j in range(2*p):
        e, c = cols[-2:]
        cols.append([c[i+1] ^ (c[i] | e[i]) for i in range(len(c)-1)])
    # Evolve west forward, using the reconstructed boundary values.
    for j in range(1,len(cols)-1):
        for t in range(len(cols[j])-1):
            check(cols[j][t+1] == cols[j+1][t] ^ (cols[j][t] | cols[j-1][t]))
    check(all(any(c[i] != c[i+p] for i in range(len(c)-p)) for c in cols if c is not center))


def main():
    for h in range(2,9):
        gates(h)
        for x in range(1 << h):
            for l in (0,1):
                for r in (0,1):
                    check(step(x,h,l,r) == scalar(x,h,l,r))
            y = x
            for b in reset(x,h):
                y = scalar(y,h,b)
            check(y == 0)
    for d in range(1,25):
        n = 2*d+1+9*((d+1)//2)
        for extra in (0,1,7):
            for white in sorted({0,extra}):
                pulse(d,n+extra,white)
    for d in (1,4,8):
        west_check(d, 1 << (2*d+9*((d+1)//2)).bit_length())
    for r in range(1,8):
        n = 1 << r
        check(all(sum((-1)**(((a^b)&i).bit_count()) for i in range(n)) == n*int(a==b)
                  for a in range(n) for b in range(n)))
    print("gates 2..8, steering 508 starts, 120 clocks, 3 western tests, Walsh orders 2..128")


if __name__ == "__main__":
    main()
