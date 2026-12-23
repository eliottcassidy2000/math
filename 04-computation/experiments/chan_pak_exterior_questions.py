"""Exterior questions on actual paths. Run beside chan_pak_independent_questions.py."""
from collections import Counter
from itertools import combinations, permutations
from math import factorial, gcd, isqrt
from chan_pak_independent_questions import covers, check, content, slots


def isprime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


def attach(B,n,tag,rev):
    # Outside vertex i loses to B iff bit i in tag is set.
    k = len(B)
    x = list(r+(tag<<k) for r in B)+[0]*n
    for i in range(n):
        if not (tag>>i)&1:
            x[k+i] |= (1<<k)-1
    for r,(i,j) in enumerate(combinations(range(n),2)):
        if rev>>r&1:
            i,j = j,i
        x[k+i] |= 1<<(k+j)
    return tuple(x)


def paths(A):
    h = [[0]*len(A) for _ in range(1<<len(A))]
    for i in range(len(A)):
        h[1<<i][i] = 1
    for m,v in enumerate(h):
        for i,r in enumerate(v):
            if r:
                w = A[i]&~m
                while w:
                    b = w&-w
                    h[m+b][b.bit_length()-1] += r
                    w -= b
    return sum(h[-1])


def fibres(A,k):
    """Read the exact visible question on every path by DFS."""
    ans = Counter()
    def extend(w,used):
        if len(w)==len(A):
            pos = [s for s,x in enumerate(w) if x<k]
            i,j = pos[0],pos[-1]
            exc = tuple(sorted(w[l+1:r] for l,r in zip(pos,pos[1:]) if r>l+1))
            ans[w[:i],exc,w[j+1:]] += 1
            return
        for x in range(len(A)):
            if used>>x&1 or w and not (A[w[-1]]>>x&1):
                continue
            extend(w+(x,),used+(1<<x))
    extend((),0)
    return ans


def match_count(A,k,tag,n):
    X = [k+i for i in range(n) if tag>>i&1]
    Y = [k+i for i in range(n) if not tag>>i&1]
    for s in range(min(len(X),len(Y)),-1,-1):
        a = sum(all(A[i]>>j&1 for i,j in zip(X0,Y0))
                for X0 in combinations(X,s) for Y0 in permutations(Y,s))
        if a:
            return s,a


def automorphisms(X):
    return sum(all((X[i]>>j&1)==(X[p[i]]>>p[j]&1)
                   for i,j in combinations(range(len(X)),2))
               for p in permutations(range(len(X))))


def census():
    F = (12,21,24,18,1)
    B = tuple(x+32 for x in F)+(0,)
    f = covers(B)
    check(f==[0,13,182,828,1752,1800,720] and content(f)==1,f)
    check(paths(attach(B,2,1,0))==221,'single')
    counts = Counter()
    prime = set()
    for tag in range(16):
        for mask in range(64):
            A = attach(B,4,tag,mask)
            v,matches = match_count(A,6,tag,4)
            H = paths(A)
            if v<2:
                check(H%13==0 and (not v or H>13),'short')
            else:
                counts[H] += 1
                check(H%13==5*matches%13,'matching')
                if isprime(H):
                    prime.add(H)
            if tag==3 or mask==0:
                obs = fibres(A,6)
                check(sum(obs.values())==H,'sum')
                hist = Counter()
                for (_,pieces,_),N in obs.items():
                    j = len(pieces)+1
                    check(N==factorial(j-1)*f[j],(tag,mask,j,N))
                    hist[j] += N
                check(set(hist)==set(range(1,v+2)),(tag,mask,hist))
                check(gcd(*obs.values())==(1 if v==2 else 13),'gcd')
    check(counts==Counter({3593:24,3645:24,3853:24,4009:48,4217:24,6549:24}),counts)
    check(prime=={3593,3853,4217},prime)
    print('all 1024 exterior choices, full matching',sorted(counts.items()))
    print('prime answers',sorted(prime))
    X = (10,28,25,16,1)
    check(attach((0,),4,5,0)==X and paths(X)==9,'hostile height')
    for s in range(1,31):
        if s.bit_count()>=2:
            check(any(0<(x&s)<s for i,x in enumerate(X) if not (s>>i&1)),'module')
    check(automorphisms(F)==automorphisms(X)==1,'rigid')
    for s in range(1,31):
        check(any(F[j] & (31^s) for j in range(5) if s>>j&1),'strong')
    for n,limit in enumerate((1,1,3,5,15),1):
        check(max(paths(attach((),n,0,t)) for t in range(1<<(n*(n-1)//2)))==limit,n)
    obs = fibres(attach(B,4,5,0),6)
    check(Counter(len(t)+1 for a,t,b in obs for _ in range(factorial(len(t))))
          == Counter({1:9,2:10,3:2}), 'exterior coefficients')
    print('hostile rigid height',paths(X))
    for a,b in [(1,1),(1,3),(1,7),(3,5)]:
        H = 2*471**a*3**b+4*104**a*2**b-5*13**a
        check(isprime(H),H)
        print('shuffled prime',a,b,H)
    check([slots(covers(F),i) for i in (1,2,3)]==[13,104,471],F)


if __name__=='__main__':
    census()
