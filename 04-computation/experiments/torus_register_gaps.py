"""Certificates for research/torus-register-gaps.md, Python 3.10+ and C++17."""
from collections import defaultdict
from functools import lru_cache
from itertools import product, permutations
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from torus_eleven_wedge import bits
from torus_fano_stopping import SEEDS, Q, plane, literal
from torus_return_heights import apply, brute, check, extend, loop, strong, prime, LUCAS

# Each row is (v, sinks, original board, root, sevenfold board, root).
INPUTS = [
    [
        (155, 0, [102,60,88,113,97,68,2], 1, [422,508,472,241,481,324,385,288,8], 5),
        (194, 2, [38,92,88,113,97,70,1], 4, [22,492,504,497,354,449,385,17,129], 4),
        (124, 3, [94,12,120,112,98,3,34], 5, [382,492,504,432,98,192,392,273,48], 5),
    ],
    [
        (115, 0, [102,28,120,81,97,74,2], 6, [350,444,504,368,480,449,386,9,128], 7),
        (256, 8, [190,204,248,176,226,194,137,0], 5, [478,492,376,112,418,449,400,268,8], 2),
        (110,15, [78,60,120,112,97,65,2], 6, [358,476,248,497,481,450,384,257,4], 8),
    ],
    [
        (121, 0, [502,508,472,497,480,68,384,288,32], 5, [390,364,376,497,483,449,129,262,64], 8),
        (148, 0, [62,76,120,48,98,66,9], 1, [318,508,344,496,480,196,385,5,160], 5),
        (256, 0, [190,204,248,176,226,194,137,0], 5, [478,492,376,112,418,449,400,268,8], 2),
    ],
]
KEYS = ["ABJJBJBBJABABJJ", "ABJBJBJBJABAJBJ", "AJJBBJBBJABAJJBBABJJ"]
CERTS = {
    193727119197156063505052757745121863159095703976164103262597546376763: (2, [2, 53, 139663, 2176466506894481500767148819, 6012446157882281440959116099894941]),
    2176466506894481500767148819: (2, [2, 3, 61, 5946629800258146176959423]),
    5946629800258146176959423: (5, [2, 3, 991104966709691029493237]),
    991104966709691029493237: (2, [2, 346603979, 714868428205271]),
    714868428205271: (7, [2, 5, 659, 108477758453]),
    108477758453: (2, [2, 7, 19, 131, 1051, 1481]),
    6012446157882281440959116099894941: (2, [2, 3, 5, 7, 108378959681, 132086043611170109647]),
    108378959681: (3, [2, 5, 59, 89, 64499]),
    132086043611170109647: (3, [2, 3, 36341, 41999, 14423473399]),
    14423473399: (3, [2, 3, 1579, 1522427]),
    193727119197156063505052757745156131088568281739931266650960499056187: (2, [2, 23, 647, 739, 14821, 107867, 16687799, 127820004029, 3045169991593, 848219658609291934387]),
    127820004029: (2, [2, 2411, 13253837]),
    3045169991593: (13, [2, 3, 42294027661]),
    42294027661: (2, [2, 3, 5, 17, 3109, 13337]),
    848219658609291934387: (2, [2, 3, 39511, 3577989499166021]),
    3577989499166021: (3, [2, 5, 43, 1283, 13451, 241079]),
    24477395541840575631446578649922943350741947429038447: (3, [2, 3, 31, 397, 13408687, 14958743, 1091120137, 504878149456637167743013]),
    504878149456637167743013: (6, [2, 3, 13, 383, 2816708784989384123]),
    2816708784989384123: (2, [2, 17, 179, 367, 1229, 5531, 185519]),
    24477395541840685461782049119979686057374681687468399: (3, [2, 3, 19, 23, 53, 13913, 161332445684569, 26157298690326356608286964583]),
    161332445684569: (14, [2, 3, 2153, 3122241169]),
    26157298690326356608286964583: (3, [2, 3, 47, 3435421419795949121130413]),
    3435421419795949121130413: (2, [2, 193, 2963, 6147277, 244313960621]),
    244313960621: (2, [2, 5, 79, 154629089]),
    44211573674356496809267918304946835335639088739732976143: (5, [2, 11, 59, 229, 122929, 2621063, 93033923, 1915021243, 2591069486295133406117]),
    2591069486295133406117: (2, [2, 23, 577, 681253, 71648481683]),
    71648481683: (2, [2, 182333, 196477]),
    44211573674356695187068340124839088953548403003837280783: (5, [2, 53, 1279, 17077, 19096245327417114119653638300938842512173947009]),
    19096245327417114119653638300938842512173947009: (11, [2, 3, 53534071231, 126718472117, 7330718800474873422481]),
    53534071231: (6, [2, 3, 5, 37, 83, 581071]),
    126718472117: (2, [2, 43, 2393, 307871]),
    7330718800474873422481: (17, [2, 3, 5, 1153, 33637, 29169231841]),
    29169231841: (11, [2, 3, 5, 7, 59, 16349]),
}


def matrix(t):
    """Height, two ordered paths, and all free registers of a tournament."""
    n = len(t)
    m = (1<<n)-1

    @lru_cache(None)
    def start(s, i):
        if s == 1<<i:
            return 1
        return sum(start(s^(1<<i), j) for j in bits(s&t[i]))

    h = [1]+[sum(start(s,i) for i in bits(s)) for s in range(1,m+1)]
    u = [0]*n
    for s in range(1,m+1):
        for i in bits(s):
            u[i] += start(s,i)*h[s^m]
    return h[-1], sum(a*b for a,b in zip(h,h[::-1])), u


def table():
    S = defaultdict(list)
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "inventory"
        src = Path(__file__).with_suffix(".cpp")
        run(["c++", "-std=c++17", "-O3", str(src), "-o", str(exe)], check=True)
        out = run([str(exe)], capture_output=True, text=True, check=True)
    sizes = [tuple(map(int,row.split())) for row in out.stderr.splitlines()]
    check(sizes == list(enumerate([1,1,6,35,353,6008,21965,15720,7327,1730,48], 3)))
    print("Strong counts through order 13 at cap 763", sizes)
    for row in out.stdout.splitlines():
        h,*t = map(int,row.split())
        check(strong(t))
        h2,f,us = matrix(t)
        check(h == h2)
        S[h].append((t,f,us))
    check({h:len(l) for h,l in S.items()} == {3:1,9:2,27:5,63:2,109:26,189:42,763:283})
    for h in sorted(S):
        print("Height classes roots", h, len(S[h]), sum(len(t) for t,f,us in S[h]))
    return S


def odd_part(n):
    return n//(n&-n)


def no_root(S):
    for c in (1,7):
        for v in (641,1223377):
            check(gcd(109*c,v*c) == c)
            check(all(v*c not in us for t,f,us in S[109*c]))
    check(all(457 % odd_part(f) for h in (3,9,27,63,189) for t,f,us in S[h]))
    check(all(odd_part(u)!=457 for t,f,us in S[189] for u in us))
    for k in (0,1,2):
        triples = [plane(SEEDS[0][-1], x, 3+3*k) for x in (0,2,7)]
        check(sum(x for x,y in triples) == 3*189)
        check(sum(y for x,y in triples) == 3*457*8**k)
        check({(x+2*y-189-914*8**k)%7 for x,y in triples} == {1,2,4})
    print("No odd free-register hits at 641 or 1223377 in either lane")
    print("No suffix two-path odd part dividing 457, no 189-core odd part 457")


def hostile_control():
    # Nonconsecutive wins still allow illegal entries in reverse order.
    B=[24,65,3,38,14,23,61]
    chain=[6,4,0]
    t=[z|(7<<7) for z in B]+[z<<7 for z in chain]
    W=257
    U=[v|(0 if W>>j&1 else 1<<10) for j,v in enumerate(t)]+[W]
    check(brute(U,10)==(1125,109,1391,109))
    print("Separated two-win test",brute(U,10))


def verifies():
    LUCAS.update(CERTS)
    b1 = {"".join(x):loop(literal("".join(x)))[1] for x in set(permutations("ABBJJ"))}
    words={"".join(v):sum(b1[w]*Q**i for i,w in enumerate(v)) for v in product(b1,repeat=3)}
    check(len(words)==27000 and min(b1.values())*Q**3 > 7*44211573674356695187068340124839088953548403003837280783)
    for k,rows in enumerate(INPUTS):
        u=(641,1223377,175)[k]
        D=2*109+6*u
        U=[v<<s for v,s,*_ in rows]
        check(sum(U)==3*u and all((x-u)%27==0 for x in U))
        check({2*(x-u)%7 for x in U}=={1,2,4})
        for v,s,T,i,R,j in rows:
            for c,A,r in [(1,T,i),(7,R,j)]:
                state=brute(A,r)
                check(state[::2]==(109*c,v*c))
                z=apply(state,"P"*s+"MK")
                check(z==(c*(109+2*(v<<s)),c*109)*2)
                check(strong(extend(A,r,"P"*s+"MK")[0]))
        bases = [
            ([40,65,3,22,7,30,61],4),
            ([2,36,9,67,15,157,567,351,127,447],3)
        ]
        key=KEYS[k]
        alt=key[:10]+"AB"+key[12:]
        check((loop(literal(alt))[1]-loop(literal(key))[1])==42*Q**2)
        for w in (key,alt):
            sign,b,q=loop(literal(w))
            check(b//2%27==23 and sign==1 and q==Q**(len(w)//5))
            P=109+2*u+b*D
            check(prime(P))
            Y=[109+2*v+b*(218+6*v) for v in U]
            check(sum(Y)==3*P and all((y-P)%54==0 for y in Y))
            check({(y-P)%7 for y in Y}=={1,2,4})
            print("Prime",w,P,"D mod 1597",D%1597)
            for c,(B,r) in zip((1,7),bases):
                if k==2:
                    z=brute(B,r)
                    check(z[::2]==(c*109,c*u))
                    R=extend(B,r,"MK"+literal(w))[0]
                    check(strong(R))
                    check(apply(z,"MK"+literal(w))[0] == P*c)
                    print("Actual factor and order",c,len(R))
                    continue
                hits=[]
                for x,bx in words.items():
                    A=1+2*bx
                    V=2+6*bx
                    h0=P*c*pow(A,-1,V)%V
                    t=(P*c-A*h0)//V
                    if t>=0:
                        check(h0>0 and t<A)
                        hits.append((x,h0,t))
                check(hits==[(w,109*c,u*c)])
        if k<2:
            print("Each lane at both primes has exactly one nonnegative solution through all 27000 words")


if __name__=="__main__":
    S=table()
    no_root(S)
    hostile_control()
    verifies()
