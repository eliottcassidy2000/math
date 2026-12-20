"""One known simple prime selects a height-minor row. Requires PARI/GP."""
from itertools import combinations
from math import gcd, isqrt
from subprocess import run


# Input candidates from https://www.fermatsearch.org/factors/faclist.php
# The exact checks below require neither completeness nor squarefreeness.
FACTORS = {
    12: [114689, 26017793, 63766529, 190274191361, 1256132134125569, 568630647535356955169033410940867804839360742060818433],
    13: [2710954639361, 2663848877152141313, 3603109844542291969, 319546020820551643220672513],
    14: [116928085873074369829035993834596371340386703423373313],
    15: [1214251009, 2327042503868417, 168768817029516972383024127016961],
    16: [825753601, 188981757975021318420037633],
    17: [31065037602817, 7751061099802522589358967058392886922693580423169],
    18: [13631489, 81274690703860512587777],
    19: [70525124609, 646730219521, 37590055514133754286524446080499713],
    21: [4485296422913],
    22: [64658705994591851009055774868504577],
    23: [167772161],
    25: [25991531462657, 204393464266227713, 2170072644496392193],
    26: [76861124116481],
    27: [151413703311361, 231292694251438081],
    28: [1766730974551267606529],
    29: [2405286912458753],
    30: [640126220763137, 1095981164658689],
    31: [46931635677864055013377],
    32: [25409026523137],
}


def check(ok):
    if not ok:
        raise AssertionError("failed partial Fermat factor check")


def certify():
    check(set(FACTORS) == set(range(12, 33)) - {20, 24})
    inputs = [p for ps in FACTORS.values() for p in ps]
    check(len(inputs) == len(set(inputs)) == 38)
    commands = '''
testprime(p) = {my(c=primecert(p)); if(type(c)=="t_INT", if(c!=p,return(0)), if(c[1][1]!=p,return(0))); primecertisvalid(c)};
''' + f'ps={inputs};for(i=1,#ps,print(testprime(ps[i])))\n'
    test = run(["gp", "-q", "-f", "-s", "512M"], input=commands,
               text=True, capture_output=True, check=True)
    if test.stdout.split() != ["1"] * len(inputs):
        raise AssertionError((test.stdout, test.stderr))


def odd_bit(x, p):
    z = pow(x, (p - 1) // 2, p)
    check(z in (1, p-1))
    return int(z != 1)


def one_factor():
    labels = [t for t in range(2, 32)
              if all(t % a for a in range(2, isqrt(t)+1))]
    rows = {}
    j_hits = []
    for n, ps in FACTORS.items():
        k = 1 << n
        choices = {}
        for p in ps:
            # R = P/p reduced modulo p, so only a compact power is needed.
            R, rem = divmod(1 + pow(2, k, p*p), p)
            check(rem == 0 and 0 < R < p)
            c = next(i for i in range(1, 11)
                     if pow(1+i*R, (p-1)//2, p) == p-1)
            lam = odd_bit(3, p)
            j = odd_bit(1 + pow(2, k//2, p), p)
            check(j == (p % (8*k) == 4*k + 1))
            if j and n not in j_hits:
                j_hits.append(n)
            for t in labels:
                # Reciprocity for P congruent to 1 mod 4. Also P = 1 mod 8.
                global_bit = 0 if t == 2 else odd_bit(1 + pow(2, k, t), t)
                if odd_bit(t, p) ^ (lam & global_bit):
                    choices.setdefault(t, (p, c, lam))
        rows[n] = choices
        t = next(t for t in (17, 23) if t in choices)
        p, c, b = choices[t]
        check(t * (1 + c) < p)
        print("n, p, c, b, t", n, p, c, b, t)
    winners = [(a, b) for a, b in combinations(labels, 2)
               if all(a in row or b in row for row in rows.values())]
    check(winners == [(17, 23)])
    check(j_hits == [12, 14, 15, 17, 18, 19, 21, 22, 23, 25, 27, 29, 30, 31, 32])
    print("prime pairs through 31", winners, "J hits", j_hits)


def five_rows():
    P = (1 << 4096) + 1
    p, *others = FACTORS[12]
    check(all(odd_bit(3, q) for q in [p, *others]))
    rows = []
    for i, (q, c) in enumerate(zip(others, (1, 2, 5, 2, 1))):
        R = P // (p*q)
        s = 1 + c*R
        check(gcd(P, s) == 1 and s % R == 1)
        check(odd_bit(s, p) == odd_bit(s, q) == 1)
        rows.append([odd_bit(s, a) for a in [p, *others]])
        if i == 0:
            for t in (5, 23, 1 + (1 << 2048)):
                check(gcd(P, t) == 1 and odd_bit(t, p) != odd_bit(t, q))
    check(len(rows) == 5)
    matrix = [[sum(x*y for x, y in zip(a, b)) % 2 for a in rows] for b in rows]
    check(matrix == [[int(i != j) for j in range(5)] for i in range(5)])
    print("F12 restriction", matrix)


if __name__ == "__main__":
    certify()
    one_factor()
    five_rows()
