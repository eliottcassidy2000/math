"""Four western series and their doubled coefficient streams. Python 3.10+."""
from hashlib import sha256
from pathlib import Path
from sys import argv

# i = 0 is the Rule 90 transport, with gamma = 1.
BANK = (0, 1, 3, 5)


def check(ok):
    if not ok:
        raise ArithmeticError("doubling certificate failed")


def times(a, b, n):
    r = 0
    while a:
        lo = a & -a
        r ^= b << (lo.bit_length()-1)
        a ^= lo
    return r & ((1 << n)-1)


def transport(i, x, n):
    """D_i x, by repeated doubling of geometric series."""
    m = (1 << n)-1
    r, h = 0, 2
    while h < n:
        y = (x << h) & m
        if i:
            s = i*h
            while s < n:
                y ^= (y << s) & m
                s *= 2
            y ^= (y << i) & m
        r ^= y
        h *= 2
    return r


def exterior(n, west, collected=None):
    """Run all cells. The exterior output calculation excludes the center."""
    m = (1 << n)-1
    a = (1 << n) | sum(((west >> (j-1)) & 1) << (n-j) for j in range(1,n))
    Y = [0]*n
    C, E = 0, 0
    for t in range(n):
        C |= ((a >> n) & 1) << t
        E |= ((a >> (n+1)) & 1) << t
        for j in range(1, n):
            Y[j] |= ((a >> (n-j)) & 1) << t
        a = (a << 1) ^ (a | (a >> 1))
    M = E & (E >> 1)
    B = C & (C >> 1)
    check(((Y[1] >> 1) ^ Y[1] ^ Y[2] ^ B) & (m >> 1) == 0)
    for i in BANK:
        alpha = (1 << (i-1)) if i else 0
        gamma = 1 ^ (alpha << 1)
        lam = transport(i, 1, n+1) >> 1
        check((times(gamma, lam, n) ^ (times(lam, lam, n) << 1) ^ 2) & m == 0)
        G = 1 ^ (M << 1)
        err, power = 0, 1
        for r in range(1, n):
            power = times(lam, power, n)
            source = times(1 ^ alpha, Y[r], n)
            if r > 1:
                source ^= Y[r] & Y[r-1]
            G ^= times(power, source, n) << 1
            if west >> (r-1) & 1:
                err ^= power
        if collected is not None:
            collected[i] = G & m
        check((G ^ C ^ (C << 1) ^ err ^ transport(i, B, n)) & m == 0)
        check((err & -err) == (west & -west) << 1)
    return C


def rows(x, n, a, b, d, adjacent=False):
    """Packed [G G^2] two-lag rows, or ordinary successive differences."""
    mask = (1 << d)-1
    length = a+b-1
    check(n == length+d-1)
    lags = (1,) if adjacent else (a,b)
    for h in lags:
        y = x ^ (x >> h)
        v = x ^ (x >> (h//2)) if h % 2 == 0 else None
        # Read by chunks to avoid long shifts for every row.
        for start in range(0, length-h, 1024):
            size = min(1024, length-h-start)
            count = size+d-1
            bits = (y >> start) & ((1 << count)-1)
            z = 0
            for j in range(count):
                t = start+j
                if v is not None:
                    bit = 0 if t & 1 else (v >> (t//2)) & 1
                else:
                    bit = (x >> ((t+h)//2 if t & 1 else t//2)) & 1
                z |= bit << j
            for j in range(size):
                yield ((bits >> j) & mask) | (((z >> j) & mask) << d)


def rank(seq, maximum):
    piv = {}
    for x in seq:
        while x:
            j = x.bit_length()
            if j not in piv:
                piv[j] = x
                if len(piv) == maximum:
                    return maximum
                break
            x ^= piv[j]
    return len(piv)


def ranks(C, a, b, d, control=False):
    n = a+b-2+d
    out = []
    for i in BANK:
        x = (C ^ (C << 1) ^ transport(i, C & (C >> 1), n)) & ((1 << n)-1)
        v = rank(rows(x, n, a, b, d), 2*d)
        if control:
            square = sum(((x >> k) & 1) << (2*k) for k in range((n+1)//2))
            check(transport(i, C & (C >> 1), n) == times(transport(i, 1, n), C & (C >> 1), n))
            s = (1 << d)-1
            def direct():
                for h in (a,b):
                    for t in range(n-d+1-h):
                        yield (((x >> t) ^ (x >> (t+h))) & s) | (
                            (((square >> t) ^ (square >> (t+h))) & s) << d)
            check(list(direct()) == list(rows(x,n,a,b,d)))
            check(rank(rows(x,n,a,b,d,True),2*d) == v)
        out.append(v)
    return out


def periodic_order(C, p):
    """Exhaust all common denominators. The two streams repeat from t=2."""
    n = 2*p+5
    B = C & (C >> 1)
    for j in range(1, p+3):
        for q in range(1, 1 << (j+1), 2):
            if not (times(q, C, n) >> j or times(q, B, n) >> j):
                # Beyond degree j+1 each filtered word is periodic.
                return j
    raise ArithmeticError("missing common periodic denominator")


def main():
    c = exterior(256, 0)
    for w in range(1,64):
        exterior(20,w)
    print("exterior checks, 256 singleton dates and 63 nonzero western starts")
    raw = Path(argv[1]).read_bytes()
    check(sha256(raw).hexdigest() == "7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435")
    check(c == sum(v << j for j,v in enumerate(raw[:256])))
    for a,b in [(13,21),(32,33),(55,89)]:
        for d in (1,4,8,16):
            ranks(c,a,b,d,True)
    for d in (16,32,64):
        a,b = 4181,6765
        n = a+b-2+d
        for p in (1,2,3,4,5):
            for w in range(1 << p):
                C = 3 ^ sum(((w >> (j%p)) & 1) << (j+2) for j in range(n-2))
                r = ranks(C,a,b,d)
                j = periodic_order(C, p)
                check(min(r) >= d and min(d, j-1) <= max(r)-d <= min(d, 2*j+5))
                if d == 16 and (p, w) == (5, 18):
                    check(j == 5 and r == [26, 27, 29, 31])
                if max(r) < 2*d:
                    check(j <= r[0]-d+1)
        sample = ranks((1<<n)-1,a,b,d)
        check(sample == [d+j for j in (1,2,4,6)])
        print("periodic controls",d,sample)
    obs = {}
    first = exterior(2598,0,obs)
    check(first == sum(v << j for j,v in enumerate(raw[:2598])))
    print("direct comparison through width 16 from 2598 exterior dates")
    F = [0,1]
    while F[-1] < 10**7:
        F.append(F[-1]+F[-2])
    for k in (2,4,8,16,32,64,128,256,512,1024,2048):
        j = next(j for j in range(3,len(F)-1) if F[j+2]+k-2 >= 98*k+322)
        a,b = F[j:j+2]
        n = a+b-2+k
        check(n <= len(raw))
        C = int.from_bytes(bytes(sum(int(v) << t for t,v in enumerate(raw[u:u+8]))
                                 for u in range(0,n,8)),"little")
        r = ranks(C,a,b,k)
        if n <= 2598:
            check(r == [rank(rows(obs[i],n,a,b,k),2*k) for i in BANK])
        print("lags",a,b,"width",k,"N",n,"ranks",*r)
        check(r == [2*k]*4)


if __name__ == "__main__":
    main()
