"""Exact certificates for research/torus-return-heights.md (Python 3.10+, stdlib)."""
from itertools import permutations, combinations
from functools import lru_cache
from math import gcd, prod, isqrt
from pathlib import Path
from torus_eleven_wedge import apices, paley, strong, check, mass, multiply, stars, bits

# Rows are source-first outmasks in the exterior. Y is the mask beaten by
# the module. A letter adds vertices in Y, never another vertex in X.
SEEDS = [
    ([22, 92, 24, 113, 96, 71, 5], 124, 5, "KPKPKPPPKPKMMMPPKKKPPMMPKKPKMPMPPKMMPM"),
    ([14, 124, 88, 112, 33, 69, 17], 116, 5, "PKMPMPKKKPM"),
    ([70, 108, 120, 113, 99, 65, 0], 117, 5, "PMMPKPPKM"),
]
BASE = [
    (2522218551532491724333, 729144024081667495431, 6837511630515807677568),
    (47792734567045, 15400922240199, 127977281460936),
]
BOARDS = {
    "P": ([0], 0), "K": ([0], 1), "M": ([0], 1),
    "U": ([254, 252, 40, 240, 228, 192, 132, 4], 14),
    "V": ([158, 252, 248, 176, 96, 65, 137, 48], 153),
    "W": ([126, 76, 120, 112, 98, 2, 32], 28),
}
BOARDS.update({c: ([2, 4, 1], w) for c,w in zip("ABCD", (0,1,3,7))})
BOARDS.update({chr(97+i): ([2,12,9,1], i) for i in range(16)})
BINARY = [["UKMMMK", "VPPKMMMK"], ["PKPKKMK", "WPKMMMK"]]
TERNARY = [
    ["PKPKPKPKPKPKPKKPKMPKKMK", "PKPKPKPKPKPKPKKKMPKKKMMPPKMMMKKMMMK"],
    ["PKPKPKKMKKMMPKMPKMK", "PKPKPKPKPKPKKPKMMMKKMMMK"],
    ["PKPKPKPKPKPKKKMMMK", "PKPKPKPKPKPKKPKMMMKKMMPKMPPKMK"],
]
SWAPS = ["PKPKKMK", "PKPKPKKMKKMMMK", "PKPKPKKMKKMMPKMPKMK", "PKPKPKPKPKPKKPKMPKMK"]


def initial(T, Y, r):
    """Enumerate orders independently, with each available gap optional or forced."""
    def polynomial(J, end=False, free=False):
        z = [0]*9
        for p in permutations(J):
            if end and p[-1] != r:
                continue
            gaps = [(Y >> p[0] & 1 or (free and p[0]==r), True)]
            for i,j in zip(p,p[1:]):
                marked = (Y >> j & 1 or (free and j==r)) and not (Y >> i & 1)
                gaps.append((marked, T[i] >> j & 1 or (free and j==r)))
            if not end:
                gaps.append((not (Y >> p[-1] & 1), True))
            a = [1]
            for marked, direct in gaps:
                if not marked and not direct:
                    break
                if marked:
                    a = [x*direct+y for x,y in zip(a+[0], [0]+a)]
            else:
                for i,x in enumerate(a):
                    z[i] += x
        check(not any(z[4:]))
        return z[1:4]
    J = range(len(T))
    h = polynomial(J)
    check(h == [stars(T,Y)[i] for i in range(1,4)])
    return list(zip(h, polynomial(J, end=True), polynomial(J,free=True),
                    polynomial(set(J)-{r})))


@lru_cache(None)
def measures(c):
    T, W = BOARDS[c]
    n = len(T)
    h = s = v = d = z = f = q = 0
    for p in permutations(range(n)):
        bad = [k for k in range(1,n) if not (T[p[k-1]] >> p[k] & 1)]
        if not bad:
            h += 1
            s += W >> p[0] & 1
            z += W >> p[-1] & 1
        for k in range(n+1):
            if bad and bad != [k]:
                continue
            a = int(k>0 and W >> p[k-1] & 1)
            b = int(k<n and W >> p[k] & 1)
            f += 1
            v += a
            q += b
            d += a*b
    return h,s,v,d,z,f,q


def apply(x, word):
    h,e,u,g = x
    for c in word:
        if c=="M":
            h,e,u,g = h-e+u,h-e,h+u,h
        else:
            a,s,v,d,z,f,q = measures(c)
            h,e,u,g = a*h-s*e+v*u-d*g,z*g,f*u-q*g,a*g
    return h,e,u,g


def extend(T,r,word):
    T = list(T)
    for c in word:
        B,W = BOARDS[c]
        n = len(T)
        mask = ((1<<len(B))-1)<<n
        T = [row | (mask ^ (W<<n if j==r else 0)) for j,row in enumerate(T)]
        T += [(row<<n) | ((W>>j&1)<<r) for j,row in enumerate(B)]
        if c=="M":
            r=n
    return T,r


def brute(T,r):
    def paths(U,free):
        @lru_cache(None)
        def run(M,i):
            if not (M>>i&1):
                return 0
            if M==1<<i:
                return 1
            return sum(run(M^(1<<i),j) for j in bits(M^(1<<i))
                       if (free and i==r) or T[j]>>i&1)
        return [run(U,i) for i in range(len(T))]
    S = (1<<len(T))-1
    H = paths(S,False)
    return sum(H),H[r],sum(paths(S,True)),sum(paths(S^(1<<r),False))


def dot(weights, rows):
    return tuple(sum(a*b for a,b in zip(weights,col)) for col in zip(*rows))


TAG = {
  1: [([14,60,56,48,33,1],51,4,"KKMPPMMPKMPMPPKMMPM"),
      ([46,92,120,112,97,66,1],115,0,"PPPMMMPKPPKPMKMMPM")],
  5: [([14,60,56,48,33,1],51,4,"KKMPPMMPKMPMMPMPKKKPM"),
      ([46,92,120,112,97,66,1],115,0,"PPPMMMPKPPKPMKPKMMPKjMK")],
  7: [([30,28,24,16,0],21,2,"PPKMMPPPKPKKKKKPM"),
      ([78,124,88,112,97,69,0],121,0,"MKPKKKKKMMPPKMMPKKKPKPM")],
}


def extra_seeds():
    pairs = [((h-1)%48,d%48) for h,g,d in BASE]
    for residue,starts in TAG.items():
        scales=[]
        for T,Y,r,w in starts:
            n=len(T)
            check(n-Y.bit_count()==2 and Y>>r&1)
            U=[v|((1-(Y>>i&1))<<n) for i,v in enumerate(T)]+[Y]
            check(strong(extend(U,r,w)[0]))
            rows=initial(T,Y,r)
            check(rows==list(labelled_initial(T,Y,r)))
            a=apply(dot((1,60,-300),rows),w)
            check(abs(a[0])==1 and a==(a[0],3*a[0],a[0],3*a[0]))
            h,g,u,z=apply(dot((2834747,61596018,618485178),rows),w)
            d=3*h-g
            lower=h+a[0]-1
            check(h==u and g==z and lower%8==residue and lower%6==5 and d%24==0 and d%7)
            scales.append(d)
            pairs.append(((lower+1)%48,d%48))
            print("Extra seed, mask, root, word, sign, lower, scale",residue,Y,r,w,a[0],lower,d)
        m=gcd(*scales)
        check(m=={1:288,5:384,7:96}[residue])
        while m%2==0:
            m//=2
        while m%3==0:
            m//=3
        check(m==1)
    check(pairs==[(12,0),(36,24),(42,0),(18,0),(6,0),(30,0),(24,0),(24,0)])
    image={(e*c+j*d+t)%48 for c,d in pairs for e in (-1,1) for j in range(48) for t in (-1,1)}
    check(image=={i for i in range(2,47) if gcd(i,6)==1})
    print("All integral unit-step reads mod 48",sorted(image))


def labelled_initial(T,Y,r):
    """Independent subset recursion with labelled copies of the visit marker."""
    n=len(T)
    X=((1<<n)-1)^Y
    for k,multiplicity in [(1,1),(2,2),(3,6),(4,24)]:
        markers=((1<<k)-1)<<n
        W=[v | (markers if X>>i&1 else 0) for i,v in enumerate(T)]+[Y]*k
        counts=brute(W,r)
        check(all(t%multiplicity==0 for t in counts))
        if k==4:
            check(not any(counts))
        else:
            yield tuple(t//multiplicity for t in counts)


def extended_bank():
    """Separate the 2,3 components from all other prime factors of a scale."""
    rows = Path(__file__).with_name("torus_return_starts.txt").read_text().splitlines()
    check(len(rows)==75)
    all_pairs=[(h-2,d) for h,g,d in BASE]
    for starts in TAG.values():
        for T,Y,r,w in starts:
            v=initial(T,Y,r)
            h,g,u,z=apply(dot((2834747,61596018,618485178),v),w)
            e=apply(dot((1,60,-300),v),w)[0]
            all_pairs.append((h+e-1,3*h-g))
    bank=[]
    for line in rows:
        Y,r,w,*T=line.split()
        Y,r,T=int(Y),int(r),list(map(int,T))
        n=len(T)
        check(min(n-Y.bit_count(),Y.bit_count())==2 and Y>>r&1)
        U=[v|((1-(Y>>i&1))<<n) for i,v in enumerate(T)]+[Y]
        check(strong(extend(U,r,w)[0]))
        v=initial(T,Y,r)
        check(v==list(labelled_initial(T,Y,r)))
        h,g,u,z=apply(dot((2834747,61596018,618485178),v),w)
        a=apply(dot((1,60,-300),v),w)
        check(abs(a[0])==1 and a==(a[0],3*a[0],a[0],3*a[0]))
        d=3*h-g
        lower=h+a[0]-1
        check(h==u and g==z and lower%6==5 and d%48==0 and d%7)
        bank.append((lower,d))
    check(len(set(bank))==len(bank))
    def coprime(x,y):
        m=gcd(x[1],y[1])
        while m%2==0:
            m//=2
        while m%3==0:
            m//=3
        return m==1
    certificate=[]
    for a in range(5,288,6):
        hits=[i for i,(h,d) in enumerate(bank) if (h-a)%gcd(2*d,288)==0]
        i,j=next((i,j) for i,j in combinations(hits,2) if coprime(bank[i],bank[j]))
        for k in (i,j):
            h,d=bank[k]
            check(any((h+2*d*t-a)%288==0 for t in range(3)))
        certificate.append((i,j))
    print("Index pairs for lower 5,11,...,287 mod 288 (zero-based)")
    for i in range(0,48,8):
        print(certificate[i:i+8])
    all_pairs+=bank
    missing=[r for r in range(5,864,6)
             if not any((r+1-e*(h+1))%gcd(864,d)==0 for h,d in all_pairs for e in (-1,1))]
    check(missing==[383,479,863] and all(prime(a) for a in missing))
    print("All preparations, omitted lower classes of integral unit-step reads mod 864",missing)
    return bank,certificate


def target_example(p, target, bank, certificate, exponent=1):
    """Construct a physical word for one prescribed class. Memory grows with M."""
    check(p>=5 and target in (p,7*p) and prime(p) and exponent>=1)
    M=(7*p)**exponent
    low=target-2*(target%6==1)
    i=next(i for i in certificate[(low%288-5)//6] if bank[i][1]%p)
    h,d=bank[i]
    digit=next(t for t in range(3) if (h+2*d*t-low)%288==0)
    pre=next(w for w in TERNARY[digit] if gcd(loop(w)[2],M)==1)
    if loop(pre)[0]<0:
        pre+=next(w for w in TERNARY[2] if gcd(loop(w)[2],M)==1)
    e,b,m=loop(pre)
    check(e==1 and (h+b*d-low)%288==0 and (2*d*m)%288==0)
    goal=(low-h-b*d)*pow(2*d*m,-1,M)%M
    for j,k in ((0,1),(1,2),(0,3)):
        a,c=SWAPS[j],SWAPS[k]
        r,s=loop(a+c)[1]//2,loop(c+a)[1]//2
        Q=loop(a+c)[2]
        if gcd(Q*(r-s),M)==1:
            break
    else:
        raise ArithmeticError("no swap")
    table={0:""}
    # Add a pair before the existing word. A single representative suffices
    # for each residue because its remaining action is purely affine.
    while goal not in table:
        table={(z+Q*y)%M:bit+t for z,bit in [(r,"0"),(s,"1")] for y,t in table.items()}
    address=table[goal]
    word=pre+"".join(a+c if q=="0" else c+a for q in address)
    g=3*h-d
    left=apply((h,g,h,g),word)[0]
    right=apply((h+2,g+6,h+2,g+6),word)[0]
    check(right==left+2 and (left-low)%(288*M)==0)
    print("Target, index, prefix, swaps, bits, endpoint digits",
          target,i,pre,(j,k),address,len(str(left+target-low)))
    return i,word,left,right


def test_seeds():
    core = paley(11)
    core[0] ^= 2
    core[1] ^= 1
    weights = []
    for xy in (0,1):
        block = apices(core,238,882,xy)
        check(strong(block))
        u = mass(block)
        u[0] = 0
        v = multiply(u,u)
        weights.append([u[-1], v[-1], sum(a*b for a,b in zip(u,reversed(v)))])
    check(weights == [[2834747,61596018,618485178], [2834749,61596138,618484578]])
    print("Ordered covers",weights)
    for i,(T,Y,r,word) in enumerate(SEEDS):
        check((len(T), r in list(bits(Y))) == (7,True))
        X = ((1<<len(T))-1)^Y
        check(min(X.bit_count(),Y.bit_count()) <= 2 or
              all((T[j]&X) & ~((1<<3)|(1<<0))==0 for j in bits(Y)))
        rows = initial(T,Y,r)
        check(rows==list(labelled_initial(T,Y,r)))
        final = [apply(x,word) for x in rows]
        delta = dot((1,60,-300),final)
        start = dot(weights[0],final)
        check(tuple(y-x for x,y in zip(start,dot(weights[1],final))) == tuple(2*d for d in delta))
        print("Seed",i,"initial",rows,"half difference",dot((1,60,-300),rows))
        print("Final",final,"registers",start,"half difference",delta)
        U = [x|((X>>j&1)<<7) for j,x in enumerate(T)]+[Y]
        check(strong(extend(U,r,word)[0]))
        if i<2:
            h,g,D = BASE[i]
            check(start==(h,g,h,g) and D==3*h-g and delta==(-1,-3,-1,-3))
        else:
            check(start==(6422660367661,2400233383976,6495795403728,2473368420043))
            check(delta==(-1,-56,0,-55))
            for j in range(1,11):
                t="P"*j+"K"
                check(apply(delta,t)[0]==-1)
                check(apply(start,t)[0]==start[0]+2**j*start[2])
            check(apply(delta,"PKK")[0]==109)
    check(all(d%24==0 and (h-2)%24==11 for h,g,d in BASE))
    check(gcd(BASE[0][2],BASE[1][2])==24 and all(d%7 for h,g,d in BASE))


LUCAS = {
    1223: (5, [2, 13, 47]),
    1579: (3, [2, 3, 263]),
    1607: (5, [2, 11, 73]),
    1697: (3, [2, 53]),
    2087: (5, [2, 7, 149]),
    3109: (6, [2, 3, 7, 37]),
    3307: (2, [2, 3, 19, 29]),
    4729: (17, [2, 3, 197]),
    13229: (2, [2, 3307]),
    15193: (5, [2, 3, 211]),
    18917: (2, [2, 4729]),
    26387: (2, [2, 79, 167]),
    28927: (3, [2, 3, 1607]),
    31769: (6, [2, 11, 19]),
    41113: (5, [2, 3, 571]),
    44029: (6, [2, 3, 1223]),
    151337: (3, [2, 18917]),
    1002739: (2, [2, 3, 11, 15193]),
    2541817: (10, [2, 3, 43, 821]),
    3082031: (7, [2, 5, 7, 44029]),
    10867537: (10, [2, 3, 163, 463]),
    12567983: (10, [2, 7, 23, 1697]),
    43470149: (2, [2, 10867537]),
    51148091: (2, [2, 5, 7, 23, 31769]),
    40931300023: (5, [2, 3, 113, 2087, 28927]),
    152579026687: (3, [2, 3, 37, 223, 3082031]),
    138560468776291: (2, [2, 3, 5, 11, 17, 41, 79, 2541817]),
    12388840303161503: (5, [2, 151337, 40931300023]),
    12546479617622925859: (3, [2, 3, 13, 19, 1579, 41113, 43470149]),
    348173609539636463563: (2, [2, 3, 7, 37, 13229, 152579026687]),
    22734221067132741656507: (2, [2, 3109, 26387, 138560468776291]),
    22734221067132741656509: (2, [2, 3, 151, 12546479617622925859]),
    190620342330167370072250673174099: (2, [2, 23, 947, 12567983, 348173609539636463563]),
    190620342330167370072250673174101: (2, [2, 3, 5, 1002739, 51148091, 12388840303161503]),
}


@lru_cache(None)
def prime(p):
    if p not in LUCAS:
        check(1 < p < 10**13)
        check(all(p%d for d in range(2,isqrt(p)+1)))
        return True
    a,divisors = LUCAS[p]
    n = p-1
    check(pow(a,n,p)==1)
    for q in divisors:
        check(1<q<p and prime(q) and n%q==0)
        check(gcd(pow(a,(p-1)//q,p)-1,p)==1)
        while n%q==0:
            n //= q
    check(n==1)
    return True


@lru_cache(None)
def loop(w):
    check(w.endswith("MK"))
    s = apply((1,3,1,3),w)
    e = s[0]
    check(abs(e)==1 and s==(e,3*e,e,3*e))
    b,z,u,g = apply((0,-1,0,-1),w)
    m = 3*b-z
    check((u,g)==(b,z) and m>1 and m%2==0)
    return e,b,m


def test_alphabet():
    words = Path(__file__).with_name("torus_return_words.txt").read_text().split()
    check(len(words)==154)
    alphabet = list(map(loop,words))
    letters = set("".join(words+SWAPS+sum(BINARY+TERNARY,[])))
    for c in sorted(letters):
        for a in range(3):
            T = [2,4,1]
            T1,r = extend(T,a,c)
            check(brute(T1,r)==apply(brute(T,a),c))
        T = [6,4,0]
        T1,r = extend(T,0,c)
        check(brute(T1,r)==apply(brute(T,0),c))
    # Intervals [low,high]/(6m). Check separation by integer cross products.
    def interval(L):
        s,b,m = L
        return 6*b+min(2*s,3*s),6*b+max(2*s,3*s),6*m
    intervals = list(map(interval,alphabet))
    for l,u,d in intervals:
        check(d<3*l and 2*u<d)
    for (l,u,d),(ll,uu,dd) in combinations(intervals,2):
        check(u*dd<ll*d or uu*d<l*dd)
    def weight(m):
        lo,hi = 0,10**9
        while lo+1<hi:
            a = (lo+hi)//2
            if a**25*m**9 <= 10**225:
                lo = a
            else:
                hi = a
        return lo
    total = sum(weight(m) for s,b,m in alphabet)
    check(total>10**9)
    print("Disjoint letters, floor sum / 1e9",len(words),total)
    print("Basic loops",alphabet[:2])
    check(alphabet[:2]==[(1,28,78),(1,30,82)])
    check(28+78*30-30-82*28==42)
    for p,choices in ((2,BINARY),(3,TERNARY)):
        for j,pair in enumerate(choices):
            scales=[]
            for w in pair:
                e,b,m=loop(w)
                check(b%2==0 and e*b//2%p==j and m%p==0 and m%(p*p))
                check(gcd(m,7)==1 and (p==3 or gcd(m,3)==1))
                scales.append(m)
                print("Digit",p,j,w,e,b,m)
            g=gcd(*scales)
            while g%2==0:
                g//=2
            while g%3==0:
                g//=3
            check(g==1)
    factors=[]
    for i,j in ((0,1),(1,2),(0,3)):
        e,b,m = loop(SWAPS[i])
        f,c,n = loop(SWAPS[j])
        check(e==f==1 and b%2==c%2==0)
        value = (b*(1-n)+c*(m-1))//2
        factors.append(abs(value)*m*n)
        print("Swap",i,j,b,m,c,n,value)
    g=gcd(*factors)
    check(g==96 and all(v%7 for v in factors))
    while g%2==0:
        g//=2
    while g%3==0:
        g//=3
    check(g==1)
    for k,i,j,p in [(0,5,36,190620342330167370072250673174099),
                    (1,0,50,22734221067132741656507)]:
        h,g,d = BASE[k]
        w = words[i]+words[j]
        x = apply((h,g,h,g),w)[0]
        y = apply((h-2,g-6,h-2,g-6),w)[0]
        check(sorted((x,y))==[p,p+2] and prime(p) and prime(p+2))
        T,Y,r,start = SEEDS[k]
        U = [row|((1-(Y>>i&1))<<7) for i,row in enumerate(T)]+[Y]
        F,_ = extend(U,r,start+w)
        check(strong(F))
        print("Twin primes, seed, indices, order",p,p+2,k,i,j,len(F)+12)


def sevenfold():
    def port(v):
        check(v%2==1 and v>1)
        bits = bin(v-1)[2:][::-1]
        check(bits[0]=="0" and bits[-1]=="1")
        return 1+sum(2**(j-i-1)+(j==i+1) for j,t in enumerate(bits) if t=="1"
                     for i,u in enumerate(bits[:j]) if u=="0")
    p=6422660367659
    u,v=1780451,9705045
    check(prime(p) and port(u)*port(v)+2*u*v==7*p)
    print("Exact p and 7p, ports",p,7*p,(port(u),u),(port(v),v))


if __name__=="__main__":
    check(gcd(308821756,18081467)==1)
    test_seeds()
    extra_seeds()
    bank,certificate=extended_bank()
    for p in (23,41,61,83,101,383,479,863):
        for target in (p,7*p):
            target_example(p,target,bank,certificate)
    test_alphabet()
    sevenfold()
