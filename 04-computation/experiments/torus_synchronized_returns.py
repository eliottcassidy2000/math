"""Replay the finite certificates in research/torus-synchronized-returns.md."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt
from pathlib import Path

from torus_return_heights import apply, brute, check, extend, loop, strong
from torus_return_digits import TRIPLES
from torus_free_binary_starts import reverse

HERE = Path(__file__).parent
Q = 25366448111847648
ROOTS = [(339,914),(349,946),(445,1202),(691,1858)]
CORES = {}
GROUPS = {}


def decode(t):
    n = (1+isqrt(1+8*len(t)))//2
    check(n*(n-1)==2*len(t) and n<=10 and set(t)<={'0','1'})
    T = [0]*n
    for c,(i,j) in zip(t,combinations(range(n),2)):
        if c=='0':
            i,j = j,i
        T[i] |= 1<<j
    return T


def seeds():
    rows = (HERE/'torus_sync_boards.txt').read_text().splitlines()
    check(len(rows)==40)
    for i,row in enumerate(rows):
        a,d,*data = row.split()
        l,d = int(a),int(d)
        check(len(data)==8 and l%2==1 and d%2==0)
        z = l,d
        GROUPS.setdefault(ROOTS[i//10],[]).append(z)
        CORES[z] = []
        for f,r in product((1,7),(0,2)):
            T,k = decode(data.pop(0)),int(data.pop(0))
            check(0<=k<len(T))
            h,e,u,g = brute(T,k)
            H = f*l+r
            check(h==3*H-f*d and h+2*u==H)
            U,m = extend(T,k,"MK")
            check(strong(U) and apply((h,e,u,g),"MK")== (H,h,H,h))
            if i%10==0:
                check(brute(U,m)==(H,h,H,h))
            CORES[z].append((U,m))
    for z,cells in GROUPS.items():
        l,d = z
        tree = {(l*2**k+v,d*2**k) for k in range(3)
                for v in range(1-2**k,2**k,2)}
        check(set(cells[:7])==tree)
        parents = cells[7:]
        check(sum(x for x,y in parents)==3*l and sum(y for x,y in parents)==3*d)
        check({(x-l)%7 for x,y in parents}=={1,2,4})
        check(all((y-d)%7==0 for x,y in parents))
        check(d%4==2 and gcd(d,21)==gcd(l,d)==1)
        print('Root and parents',z,parents)
    for a in (1,3):
        ds = [d for l,d in ROOTS if l%4==a]
        check(len(ds)==2 and gcd(*ds)==2)
    print('Verified',len(rows)*4,'rooted inputs, all four boards per node checked')


def primes():
    cert = {}
    for line in (HERE/'torus_sync_primes.txt').read_text().splitlines():
        p,a,*factors = map(int,line.split())
        cert[p] = a,factors

    @lru_cache(None)
    def test(p):
        if p<=20000:
            return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
        a,factors = cert[p]
        check(pow(a,p-1,p)==1)
        rem = p-1
        for q in factors:
            check(1<q<p and rem%q==0 and test(q))
            check(pow(a,(p-1)//q,p)!=1)
            while rem%q==0:
                rem //= q
        return rem==1
    check(all(test(p) for p in cert))
    print('Prime certificates above 20000',len(cert))
    return test


def swaps():
    test = primes()
    L,D = ROOTS[1]
    pieces = dict(zip("ABJ",TRIPLES[0]))
    def expand(w):
        return ''.join(pieces[c] for c in w)
    digits = {''.join(w):loop(expand(w))[1]//2 for w in set(permutations("ABBJJ"))}
    check(len(set(digits.values()))==30 and all(0<=x<Q for x in digits.values()))
    check(all(loop(expand(w))==(1,2*x,Q) for w,x in digits.items()))
    hist = [0]*27
    for a,b,c in product(digits.values(),repeat=3):
        hist[(a+Q*b+Q*Q*c)%27] += 1
    check(hist==[1000]*27)
    print('Ternary depth 3, each of 27 classes has',hist[0],'orders')
    for w,i in [('BAJJBAJBJBJBBAJ',0),('AJBBJJJBBABAJJB',2)]:
        lo,hi = w,w[:5*i]+'AB'+w[5*i+2:]
        check(w[5*i:5*i+2]=='BA')
        out = []
        for word in (lo,hi):
            t = expand(word)
            sig,b,m = loop(t)
            check(sig==1 and m==Q**3)
            a = b//2
            for j in range(3):
                a,k = divmod(a,Q)
                check(k==digits[word[5*j:5*j+5]])
            check(a==0)
            N = L+D*b
            check(test(N) and N%7==6)
            heights = []
            for x,d in GROUPS[L,D]:
                v = x+d*b
                heights.append(v)
                for (f,r),(T,k) in zip(product((1,7),(0,2)),CORES[x,d]):
                    h = f*x+r
                    g = 3*h-f*d
                    H = f*v+r
                    G = 3*H-m*f*d
                    check(apply((h,g,h,g),t)==(H,G,H,G))
                    if (x,d)==(L,D):
                        U,q = extend(T,k,t)
                        check(strong(U) and len(U)==len(T)+150)
            check(sum(heights[7:])==3*N and {y%7 for y in heights[7:]}=={0,1,3})
            print(word,'digit residue',b//2%27,'prime',N,'sevenfold',7*N)
            out.append((N,b))
        check(out[1][0]-out[0][0]==42*D*Q**i)
        check((out[0][1]-out[1][1])%54==0 if i==2 else (out[0][1]-out[1][1])%54!=0)
    # A periodic tail would put a point k/(2D) in a first-digit interval.
    alphabet = sorted(digits.values())
    check(min(b-a for a,b in zip(alphabet,alphabet[1:]))==21)
    for l,d in ROOTS:
        check(not any(k*Q//(2*d) in alphabet for k in range(2*d+1)))
    print('Digit extrema and minimum gap',alphabet[0],alphabet[-1],21)
    print('Rational grid intersections at all four roots',0)
    # Width of the entire real digit set versus one digit spacing.
    check(Fraction(max(digits.values())-min(digits.values()),Q-1)<Fraction(1,250))


def exact_join():
    left = [('111111100111111',0),('110011111111111110111110111111111111',0)]
    right = [(596159,'110010111110011111110111011111111111',6),
             (742559,'110010101111001110111111011111110111',6),
             (831647,'111100011111000101101111111111111111',3)]
    for p,t,r in right:
        V = decode(t)
        h,_,u,_ = brute(V,r)
        check(11*h+200*u==p)
        for f,(v,k) in zip((1,7),left):
            T = decode(v)
            H,_,U,_ = brute(T,k)
            check((H,U)==(11*f,100*f))
            A,_ = extend(T,k,'P')
            n = len(A)
            W = [a|(((1<<len(V))-1)<<n) for a in A]+[a<<n for a in reverse(V)]
            W[k] ^= 1<<(n+r)
            W[n+r] ^= 1<<k
            check(strong(W))
            # Count by forward recursion only on reachable subsets.
            @lru_cache(None)
            def walk(mask,last):
                if not mask:
                    return 1
                m = mask&W[last]
                ans = 0
                while m:
                    v = m&-m
                    ans += walk(mask^v,v.bit_length()-1)
                    m -= v
                return ans
            check(sum(walk((1<<len(W))-1-(1<<i),i) for i in range(len(W)))==f*p)
            walk.cache_clear()
        print('Paired join',p,7*p,'right profile',h,u)


if __name__=='__main__':
    exact_join()
    seeds()
    swaps()
