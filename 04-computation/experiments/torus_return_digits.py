"""Certificates for research/torus-return-digits.md. Run with Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd
from pathlib import Path

from torus_return_heights import (
    BINARY, BOARDS, TERNARY, apply, brute, check, dot, extend, initial,
    labelled_initial, loop, prime, strong,
)

# Each row gives the lower tournament, first switch and a disjoint second switch.
FACES = {
    383: ([158,204,184,112,226,195,133,8], (0,2), (1,3)),
    479: ([182,204,56,241,98,194,133,20], (1,2), (0,4)),
    863: ([158,508,376,432,480,449,393,260,1], (6,7), (3,8)),
    2681: ([888,5,457,2,974,478,650,523,202,302], (2,9), (3,8)),
    3353: ([902,248,34,757,197,657,677,4,254,406], (4,9), (5,6)),
    6041: ([246,72,930,117,262,722,148,26,235,475], (0,2), (1,5)),
}
DYADIC = {
    9: ([22,28,8,17,4], (1,4)),
    17: ([46,60,56,48,1,16], (0,3)),
    33: ([86,124,120,113,96,1,32], (4,5)),
    65: ([102,124,88,113,33,68,16], (3,5)),
}
# T, switch, root, h, u
SMALL = [
    ([54,60,56,49,32,0], (0,4), 0, 5, 28),
    ([106,92,25,112,33,70,20], (1,2), 6, 133, 172),
    ([70,124,120,113,97,65,0], (2,4), 3, 23, 106),
    ([78,92,56,48,97,67,12], (1,4), 6, 131, 176),
]
TRIPLES = [
    ("jMK", "PKPKKMK", "VPPKMMMK"),
    ("jMMKPKKKMhMK", "UKMMMK"*2, "PKPKPKPKPKPKKPKMPKMKUKMMMK"),
]


def flip(T, edge):
    i,j = edge
    U = list(T)
    U[i] ^= 1<<j
    U[j] ^= 1<<i
    return U


def height(T):
    """Direct enumeration of valid paths, independently of the subset DP."""
    def visit(rem, out):
        if not rem:
            return 1
        s = 0
        choices = rem & out
        while choices:
            bit = choices & -choices
            choices -= bit
            s += visit(rem^bit,T[bit.bit_length()-1])
        return s
    M = (1<<len(T))-1
    return visit(M,M)


def squares():
    check(set(FACES)=={t*p for p in (383,479,863) for t in (1,7) if prime(p)})
    for n,(T,e,f) in FACES.items():
        check(len(set(e+f))==4)
        U = flip(T,e)
        boards = [T,U,flip(T,f),flip(U,f)]
        check(all(strong(V) and brute(V,0)[0]==height(V) for V in boards))
        x,y,z,t = map(height,boards)
        check(x==n and y==n+2 and y<z<t)
        print("Two flips",x,y,z,t,"mixed difference",x+t-y-z)
    counts = Counter()
    for mask in range(1<<10):
        T = [0]*5
        for k,(i,j) in enumerate(combinations(range(5),2)):
            if mask>>k&1:
                i,j = j,i
            T[i] |= 1<<j
        counts[height(T)] += 1
    check(counts[5]>0 and counts[7]==0)
    print("Five-site labelled histogram", sorted(counts.items()))
    for n,(T,e) in DYADIC.items():
        check(height(T)==n and height(flip(T,e))==n+2)
        print("Dyadic pair",n,n+2,"core size",len(T))


def first_pairs():
    from torus_eleven_wedge import prime as is_prime
    P = {p for p in range(5,100) if is_prime(p) and p!=7}
    targets = P | {7*p for p in P} | {49,63,343}
    rows = Path(__file__).with_name("torus_first_pairs.txt").read_text().splitlines()
    counts = Counter()
    for row in rows:
        n,step,i,j,*T = map(int,row.split())
        targets.remove(n)
        U = flip(T,(i,j))
        check(abs(step)==2 and len(T)<=9 and strong(T))
        check(strong(U) or n==5)
        check(height(T)==brute(T,0)[0]==n)
        check(height(U)==brute(U,0)[0]==n+step)
        counts[step] += 1
    check(not targets)
    print("First hundred and exceptional factors, steps",sorted(counts.items()))


def physical_examples():
    """Solve at 864*7*p. Re-evaluate both actual register vectors."""
    from torus_return_heights import SWAPS
    A,B,J = TRIPLES[0]
    blocks = ["".join(w) for w in sorted(set(permutations((A,B,B,J,J))))]
    a,b = SWAPS[:2]
    for p in (383,479,863):
        M = 7*p
        r = 0
        C,D = 4536,12556
        check(gcd(2*D,864*M)==8)
        # Swap bits are indexed from outside inward by prepending.
        Q = loop(a+b)[2]
        moves = [(loop(w)[1]//2,w) for w in (a+b,b+a)]
        check(gcd(Q*(moves[0][0]-moves[1][0]),M)==1)
        table = {0:""}
        while len(table)<M:
            table = {(t+Q*k)%M:w+tail for t,w in moves for k,tail in table.items()}
            check(len(next(iter(table.values())))<=100*len(a+b))
        for n in (p,7*p):
            c = n+1 if n==p else n-1
            m = 108*M
            x = ((c-C)//8)*pow(D//4,-1,m)%m
            word = ""
            for base in (2,2,3,3,3):
                choices = BINARY[x%2] if base==2 else blocks
                w = next(w for w in choices if loop(w)[1]//2%base==x%base
                         and gcd(loop(w)[2],M)==1)
                _,h,q = loop(w)
                m //= base
                x = (x-h//2)//base*pow(q//base,-1,m)%m
                word += w
            check(m==M)
            word += table[x]
            T = [366,252,504,432,481,448,392,257,2]
            full = "K"*r+"MK"+word
            L,U = [apply(brute(W,1),full)[0] for W in (T,flip(T,(0,3)))]
            H = L if n==p else U
            check(U==L+2 and (H-n)%(864*M)==0 and H>n)
            check(L+1==C+D*loop(word)[1])
            print("Actual lifting example, N, modulus, sites, quotient decimal length",
                  n,864*M,len(T)+sum(len(BOARDS[j][0]) for j in full),
                  len(str((H-n)//(864*M))))


def small():
    out = []
    for T,e,r,h,u in SMALL:
        a = brute(T,r)
        b = brute(flip(T,e),r)
        check((a[0],a[2],b[0],b[2])==(h,u,h+6,u-2))
        for V in (T,flip(T,e)):
            W,j = extend(V,r,"MK")
            check(strong(W) and brute(W,j)==apply(brute(V,r),"MK"))
        L,D = h+2*u,2*(h+3*u)
        check(apply(a,"MK")== (L,h,L,h))
        check(apply(b,"MK")== (L+2,h+6,L+2,h+6))
        check(gcd(D,4*3*7)==2)
        out.append((L,D))
    check([L%4 for L,D in out]==[1,1,3,3])
    check(all(gcd(out[i][1],out[i+1][1])==2 for i in (0,2)))
    print("Small (L,D)",out)


def level():
    cert = Path(__file__).with_name("torus_digit_starts.txt").read_text().splitlines()
    check(len(cert)==34)
    out = []
    for i,line in enumerate(cert):
        a,s,y,r,w,*T = line.split()
        a,s,Y,r = map(int,(a,s,y,r))
        T = list(map(int,T))
        n = len(T)
        check(a==6*(i//2) and abs(s)==1 and (Y>>r)&1)
        check(min(Y.bit_count(),n-Y.bit_count())==2)
        U = [b|((1-(Y>>j&1))<<n) for j,b in enumerate(T)]+[Y]
        check(strong(extend(U,r,w)[0]))
        data = initial(T,Y,r)
        check(data==list(labelled_initial(T,Y,r)))
        h,g,u,z = apply(dot((2834747,61596018,618485178),data),w)
        delta = apply(dot((1,60,-300),data),w)
        t = delta[0]
        check(abs(t)==1 and delta==(t,3*t,t,3*t) and h==u and g==z)
        C,D = h+t,3*h-g
        check(s*C%192==a and gcd(D,9*7)==3 and 9<C<D-8)
        out.append((C,D))
        if i%2:
            m = gcd(D,out[i-1][1])
            while m%2==0:
                m //= 2
            check(m==3)
            print("Midpoint +/-",a,"mod 192",out[-2:])
    check({(s*c)%192 for c,d in out for s in (-1,1)}==set(range(0,192,6)))
    return out


def digits(seed):
    C,D = seed
    scales = []
    for A,B,J in TRIPLES:
        pieces = {"A":A,"B":B,"J":J}
        vs = [loop(w) for w in (A,B,J)]
        print("Basic letters",vs)
        check([(e,b%6,m%3) for e,b,m in vs]==[(1,4,0),(1,0,1),(1,2,1)])
        spread = loop(A+B)[1]-loop(B+A)[1]
        check(spread%6==0 and spread%9 and (scales or spread==42))
        check(len({loop(w)[1]//2%9 for w in (A+B+B,B+A+B,B+B+A)})==3)
        tab = {}
        n = set()
        for z in sorted(set(permutations("ABBJJ"))):
            w = "".join(pieces[c] for c in z)
            e,b,Q = loop(w)
            n.add(sum(len(BOARDS[c][0]) for c in w))
            check(e==1 and b%2==0 and 0<b//2<Q)
            check(b//2%3==(2+z[:z.index("A")].count("J"))%3)
            tab["".join(z)] = b//2
        check(len(n)==1 and len(set(tab.values()))==30)
        check(gcd(Q,9*7)==3 and all(loop(w)[2]>1 for w in pieces.values()))
        check(Q==vs[0][2]*(vs[1][2]*vs[2][2])**2)
        hist = Counter({0:1})
        for j in range(1,5):
            nxt = Counter()
            for x,f in hist.items():
                for y in tab.values():
                    nxt[(y+Q*x)%3**j] += f
            check(len(nxt)==3**j and set(nxt.values())=={10**j})
            hist = nxt
        print("Swap, Q, sites, counts at depth four",spread,Q,n.pop(),len(hist),hist[0])
        if not scales:
            image = {}
            for z,b in tab.items():
                check((C+2*b*D)%96==0)
                image.setdefault((C+2*b*D)//96%9,z)
            check(len(image)==9)
            print("One permutation per residue mod 9",sorted(image.items()))
            for z in ("BJJAB","BBAJJ","BBJAJ"):
                print(z,"lower mod 864",(C+2*D*tab[z]-1)%864)
        scales.append(Q)
    check(gcd(*scales)==96)
    for i,words in enumerate(BINARY):
        check(gcd(*(loop(w)[2] for w in words))==2)
        for w in words:
            e,b,m = loop(w)
            check(e==1 and b%4==2*i and gcd(m,4*3*7)==2)
    e,b,_ = loop(TERNARY[2][0])
    check(e==-1 and b%2==0)
def adjustable():
    T = [366,252,504,432,481,448,392,257,2]
    V = flip(T,(0,3))
    for i,W in enumerate([T,V]):
        check(strong(W))
        a = brute(W,1)
        check(a==(1049+6*i,71-2*i,1743-2*i,71-2*i))
        for r in range(13):
            z = apply(a,"K"*r+"MK")
            d = (3344<<r)-205
            C = (5016<<r)-480
            h = C-1+2*i
            check(z==(h,3*h-4*d,h,3*h-4*d))
            check(2*C+345==3*d)
            U,j = extend(W,1,"K"*r+"MK")
            check(strong(U))
            if r<=2:
                check(z==brute(U,j))
    check(prime(160031) and prime(160033))
    for m in range(3,2000,2):
        t = phi(m)
        r = (-4)%t
        d = (3344<<r)-205
        f = (3344<<(r+t))-205
        check(d%m==f%m==4%m and gcd(d,f)==1)
    print("Adjustable start, first twin control", (5016<<5)-481,(5016<<5)-479)


def earlier():
    """The eight original preparations and the 75 subsequent preparations."""
    from torus_return_heights import SEEDS, TAG
    todo = SEEDS[:2]+sum(TAG.values(),[])
    for ln in Path(__file__).with_name("torus_return_starts.txt").read_text().splitlines():
        y,r,w,*T = ln.split()
        todo.append((list(map(int,T)),int(y),int(r),w))
    check(len(todo)==83)
    for T,Y,r,w in todo:
        v = list(labelled_initial(T,Y,r))
        h,g,u,z = apply(dot((2834747,61596018,618485178),v),w)
        t = apply(dot((1,60,-300),v),w)
        a = t[0]
        check(h==u and g==z and abs(a)==1 and t==(a,3*a,a,3*a))
        yield h+a,3*h-g


def progression(bank):
    from torus_return_heights import SWAPS
    from math import lcm
    bad = 1
    for choices in BINARY+TRIPLES:
        for w in choices:
            bad *= loop(w)[2]
    products = []
    for i,j in [(0,1),(1,2),(0,3)]:
        a,b = SWAPS[i],SWAPS[j]
        s,h,Q = loop(a+b)
        t,g,R = loop(b+a)
        check(s==t==1 and Q==R and h%2==g%2==0)
        products.append(Q*abs(h-g)//2)
        bad *= products[-1]
    check(gcd(*products)==96)
    def strip(x,avoid):
        while gcd(x,avoid)>1:
            x //= gcd(x,avoid)
        return x
    bad = strip(bad,6)
    check(bad%7!=0)
    isolated = (5,13,17,41,47,53,83,101,179,181,2389,8287,64171,109961)
    for p in isolated:
        check(prime(p) and bad%p==0)
        bad = strip(bad,p)
    check(bad==1)
    G = 1
    check(len(bank)==121)
    for C,D in bank:
        f = strip(D,6)
        for p in isolated:
            f = strip(f,p)
        check(all((s*C-a)%f for s in (-1,1) for a in (0,2,6,8)))
        G = lcm(G,f)
    check(len(str(G))==1271 and gcd(G,6)==1)
    print("Extra primes excluded from cofactor",isolated)
    print("Number of fixed preparations and decimal length of G",len(bank),len(str(G)))


def phi(n):
    val = n
    p = 2
    while p*p<=n:
        if n%p==0:
            val -= val//p
            while n%p==0:
                n //= p
        p += 1 if p==2 else 2
    return val-val//n if n>1 else val


def density():
    # Work relative to p == a (mod 864), optionally also p == 1 (mod G).
    tail = Fraction(4*27*357*7*2*(30+14),3139*2**30)
    for a in (383,479,863):
        bound = Fraction(0)
        for r in range(30):
            d = (3344<<r)-205
            for m,k in ((1,2),(7,-2)):
                for s in (-1,1):
                    g = gcd(2*m,d)
                    b = k+345*s
                    if b%g:
                        continue
                    q = d//g
                    if (2*m*a+b)%(g*gcd(q,27)):
                        continue
                    top = gcd(q,27*abs(2*m+b)//g)
                    bound += Fraction(phi(top),phi(q))
        check(bound+tail<Fraction(3,1000))
        print("Residue, first 30, tail, total upper bound",a,
              *(f"{float(x):.12f}" for x in (bound,tail,bound+tail)))


if __name__=="__main__":
    squares()
    first_pairs()
    physical_examples()
    small()
    bank = level()
    digits(bank[0])
    adjustable()
    old = list(earlier())
    check([l for l in range(5,864,6)
           if all((l+1-s*C)%gcd(864,D) for C,D in old for s in (-1,1))]
          ==[383,479,863])
    progression(old+bank+[(h+2*u+1,2*(h+3*u)) for T,e,r,h,u in SMALL])
    density()
