"""Reproduce research/torus-eleven-wedge.md with Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, gcd, isqrt, prod


def check(ok):
    if not ok:
        raise ArithmeticError("failed certificate")


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def bits(mask):
    while mask:
        j = mask & -mask
        yield j.bit_length()-1
        mask -= j


def validate(T):
    n = len(T)
    for i,row in enumerate(T):
        check(0 <= row < (1<<n) and not (row>>i & 1))
        check(all(((row>>j) ^ (T[j]>>i)) & 1 for j in range(i)))


def strong(T):
    validate(T)
    for i in range(len(T)):
        a = 1<<i
        while True:
            b = a
            for j in bits(a):
                a |= T[j]
            if a == b:
                break
        if a+1 != 1<<len(T):
            return False
    return True


def paley(n):
    Q = {i*i % n for i in range(1,n)}
    return [sum(1<<((i+j)%n) for j in Q) for i in range(n)]


def reverse(T):
    return [((1<<len(T))-1) ^ (1<<i) ^ row for i,row in enumerate(T)]


def apices(T,X,Y,xy):
    n = len(T)
    full = (1<<n)-1
    return [v | ((X>>i&1)<<n) | ((Y>>i&1)<<(n+1)) for i,v in enumerate(T)] + [
        (full^X) | (xy<<(n+1)), (full^Y) | ((1-xy)<<n)]


def tails(T):
    """Ending at each vertex, each support. A zero row for the empty set."""
    validate(T)
    n = len(T)
    d = [[0]*n for _ in range(1<<n)]
    for i in range(n):
        d[1<<i][i] = 1
    for S in range(1,1<<n):
        for i in bits(S):
            w = d[S][i]
            if w:
                for j in bits(T[i] & ~S):
                    d[S | (1<<j)][j] += w
    return d


def mass(T):
    U = [sum(r) for r in tails(T)]
    U[0] = 1
    return U


def product_at_top(x,y):
    return sum(a*b for a,b in zip(x,reversed(y)))


def multiply(x,y):
    z = []
    for s in range(len(x)):
        t = s
        r = x[0]*y[s]
        while t:
            r += x[t]*y[s^t]
            t = (t-1)&s
        z.append(r)
    return z


def interpolate(grid,values):
    c = [0]*len(grid)
    for x,y in zip(grid,values):
        p = [Fraction(y,prod(x-z for z in grid if x!=z))]
        for z in grid:
            if x!=z:
                p = [a-z*b for a,b in zip([0]+p,p+[0])]
        c = [a+b for a,b in zip(c,p)]
    check(all(a.denominator==1 for a in c))
    return tuple(map(int,c))


def runs(c):
    vals = [sum(x*s**(2*i+1) for i,x in enumerate(c)) for s in range(2*len(c))]
    out = []
    while vals:
        out.append(vals[0])
        vals = [b-a for a,b in zip(vals,vals[1:])]
    return out[1:]


def walk_test(T):
    # Independent DFS from 0. Count a collision once, at the first repeat.
    n = len(T)
    good = [Counter() for _ in range(n)]
    bad = [Counter() for _ in range(n)]
    def visit(i,S,k):
        good[k][i] += 1
        if k+1 == n:
            return
        for j in bits(T[i]):
            if S>>j&1:
                bad[k+1][j] += 1
            else:
                visit(j,S|1<<j,k+1)
    visit(0,1,0)
    u = [0,1]
    for _ in range(2,n):
        u.append(-u[-1]-3*u[-2])
    c = [0,1,0,1,2,3,2,1,0,1,0]
    forces = []
    print("length, walk, simple forward, reverse, simple skew, forcing")
    for k in range(1,n):
        a,b = good[k][1],good[k][n-1]
        for j in range(1,n):
            check(good[k][j]-good[k][n-j]==(a-b)*(c[j]-c[j-1]))
        def imbalance(B):
            return B[1]-B[n-1]
        prev = bad[k-1]
        f = imbalance(bad[k])+imbalance(prev)
        f += sum(prev[i]*((row>>1&1)-(row>>(n-1)&1)) for i,row in enumerate(T))
        forces.append(f)
        check(a-b == u[k]-sum(z*u[k-j] for j,z in enumerate(forces)))
        print(k,u[k],a,b,a-b,f)
    check((a,b)==(628,1101))
    # Direct multiplication of the operators on the sum-zero lattice.
    A = lambda v: [sum(v[j] for j in bits(row)) for row in reverse(T)]
    def op(v,a,b):
        return [a*x+b*y for x,y in zip(v,A(v))]
    for i in range(1,11):
        v = [int(j==i)-int(j==0) for j in range(11)]
        for x,a,b,e,f in [(8,2,1,0,-1),(64,5,3,-1,-1)]:
            check(op(v,x+1,2)==op(op(op(v,a,b),a,b),e,f))
            check(x*x+11==3*(a*a-a*b+3*b*b)**2)


class Core:
    def __init__(self,T):
        self.T = T
        W,V = tails(T),tails(reverse(T))
        self.U = [1]+[sum(r) for r in W[1:]]
        self.W,self.V = list(zip(*W)),list(zip(*V))
        self.linear = [product_at_top(w,self.U)+v[-1] for w,v in zip(self.W,self.V)]
        q = [[product_at_top(w,v) for v in self.V] for w in self.W]
        self.skew = [[a-b for a,b in zip(row,col)] for row,col in zip(q,zip(*q))]
        self.powers = [[1]+[0]*(len(W)-1)]
        for _ in range(6):
            self.powers.append(multiply(self.powers[-1],self.U))

    def cover(self):
        return interpolate([j*j for j in range(1,7)],
                           [Fraction(p[-1],j) for j,p in enumerate(self.powers[1:],1)])

    def gain(self,X,Y):
        def select(rows,Z):
            return list(map(sum,zip(*(rows[i] for i in bits(Z))))) if Z else [0]*len(self.U)
        a,b,c,d = select(self.W,X),select(self.W,Y),select(self.V,X),select(self.V,Y)
        g = [p-q+x-y-r+s for p,q,x,y,r,s in
             zip(multiply(a,self.U),multiply(b,self.U),c,d,multiply(a,d),multiply(b,c))]
        return interpolate([i*i for i in range(1,7)],
                           [product_at_top(g,p) for p in self.powers[:6]])

    def census(self):
        # A subset sum of n columns gives all Y for the fixed X.
        n = len(self.T)
        hits,minimum = [],10**20
        for X in range(1<<n):
            initial = sum(self.linear[i] for i in bits(X))
            costs = [v+sum(self.skew[i][j] for i in bits(X)) for j,v in enumerate(self.linear)]
            totals = [0]
            for cost in costs:
                totals += [v+cost for v in totals]
            for Y in range(X+1,len(totals)):
                d = abs(initial-totals[Y])
                if d:
                    minimum = min(minimum,d)
                if d==2:
                    hits.append((X,Y))
        print("H, min nonzero gain, unordered unit switches:",self.U[-1],minimum,len(hits))
        return minimum,hits


def representatives(n):
    # All labelled orientations, skipping precisely those already relabelled.
    edges = list(combinations(range(n),2))
    seen = set()
    for k in range(1<<len(edges)):
        if k in seen:
            continue
        T = [0]*n
        for e,(i,j) in enumerate(edges):
            if k>>e&1:
                T[i] |= 1<<j
            else:
                T[j] |= 1<<i
        for p in permutations(range(n)):
            seen.add(sum(((T[p[i]]>>p[j])&1)<<e for e,(i,j) in enumerate(edges)))
        yield T
    check(len(seen)==1<<len(edges))


def stars(W,Y):
    # Order exterior vertices. Fill mandatory and optional star positions.
    c = Counter()
    for p in permutations(range(len(W))):
        optional = (Y>>p[0]&1)+1-(Y>>p[-1]&1)
        forced = 0
        for i,j in zip(p,p[1:]):
            possible = (Y>>j&1) and not (Y>>i&1)
            if W[i]>>j&1:
                optional += int(possible)
            elif possible:
                forced += 1
            else:
                break
        else:
            for i in range(optional+1):
                c[forced+i] += comb(optional,i)
    return c


def exterior_test(blocks):
    for n in range(2,7):
        count = 0
        best = 10**10
        for W in representatives(n):
            for Y in range(1<<n):
                count += 1
                if not any(W[i]&~Y for i in bits(Y)):
                    continue
                c = stars(W,Y)
                check(0<c[1]<=3*c[2])
                best = min(best,abs(c[1]+60*c[2]-300*c[3]-720*c[4]-360*c[5]))
        print("Exterior size, cases, minimum half-gap with return:",n,count,best)
        check(best==[63,63,9,9,3][n-2])
    nonempty = []
    for T in blocks:
        U = mass(T)
        V = [0]+U[1:]
        two = multiply(V,V)
        nonempty.append((V[-1],two[-1],product_at_top(two,V)))
    print("Ordered nonempty covers of the two blocks:",nonempty)
    for W,expected in [([22,92,24,113,96,71,5],(361,294,60)),
                       ([42,248,187,240,225,192,5,65],(779,637,130))]:
        Y = (1<<len(W))-4
        check(strong([row | (1<<len(W) if j<2 else 0) for j,row in enumerate(W)]+[Y]))
        c = stars(W,Y)
        check(tuple(c[i] for i in (1,2,3))==expected and max(c)==3)
        pair = [sum(c[i]*v for i,v in enumerate(t,1)) for t in nonempty]
        check(abs(pair[0]-pair[1])==2)
        print("One, two, three stars and actual heights:",expected,pair)


def common_prefix(h,q):
    a,b = 6*q+h,6*q-h
    length = 0
    while a%2==b%2:
        a = (3*a+1)//2 if a%2 else a//2
        b = (3*b-1)//2 if b%2 else b//2
        length += 1
    check(length==(12*q & -(12*q)).bit_length()-1)
    return length


def masks(T):
    core = Core(T)
    K = core.cover()
    check(K==(11010,53966,26840,3168,110,1))
    L = tuple(sum(2*v*comb(2*i+1,2*j) for i,v in enumerate(K))//11 for j in range(6))
    B = tuple((2*v-l)//5 for v,l in zip(K,L))
    check(L==core.gain(1,0) and tuple(-v for v in B)==core.gain(1,2))
    check(all(x>9*y>=0 for x,y in zip(L,B)))
    print("K/t, L, B in increasing even powers:",K,L,B)
    check(core.census()==(5738,[]))
    P = apices(T,1,2,1)
    U = mass(P)
    h,q = U[-1],product_at_top(U,U)
    check((h,q)==(751667,23595412) and strong(P) and prime(6*q+h))
    print("Intact core, (1,2), H Q 6Q+H:",h,q,6*q+h)
    T = T[:]
    T[0] ^= 2
    T[1] ^= 1
    C = Core(T)
    check(C.cover()==tuple(x-y for x,y in zip(K,B)))
    prefixes = [common_prefix(c.U[-1],c.powers[2][-1]) for c in (core,C)]
    check(prefixes==[4,7])
    print("Opposite sign parity lengths before/after core reversal:",prefixes)
    minimum,hits = C.census()
    check(minimum==2 and len(hits)==28)
    pairs = set()
    twin = set()
    primes = set()
    exceptional = []
    for x,y in hits:
        blocks = [apices(T,x,y,e) for e in (0,1)]
        check(all(strong(t) for t in blocks))
        data = []
        for t in blocks:
            U = mass(t)
            data.append((U[-1],product_at_top(U,U)))
        (h,q),(k,r) = data
        c = C.gain(x,y)
        dr = runs(c)
        lengths = common_prefix(h,q),common_prefix(k,r)
        check(lengths.count(4)==1 if (c[0]//2)%2 else lengths.count(4)!=1)
        if (x,y)==(238,882):
            check(lengths==(5,4))
        check(abs(h-k)==2 and dr[0]==k-h and dr[1]==r-q-2*(k-h))
        pairs.add(min(h,k))
        primes.update(v for v in (h,k) if prime(v))
        if prime(h) and prime(k):
            twin.add(min(h,k))
        if not (abs(dr[1])>=72 and all(v*dr[1]>=0 for v in dr[1:])):
            exceptional.append((x,y))
            check(c==tuple((k-h)//2 * j for j in (-42,50,-6,0,0,0)))
            check([abs(v) for v in dr[:5]]==[2,120,600,1440,720])
            check(not any(dr[5:]))
        print("masks, H0 H1, Q0 Q1, run differences:",x,y,h,k,q,r,dr)
    check(exceptional==[(238,882),(286,1574)])
    check(twin=={2834747,2969927,2985971} and len(pairs)==14)
    print("Distinct pairs, twin-prime starts, exceptional masks:",len(pairs),sorted(twin),exceptional)
    exterior_test([apices(T,238,882,s) for s in (0,1)])
    return primes | {142324139}


def sevenfold(primes):
    # Each row supplies p, the first board's out-neighbor masks, its root
    # and the odd second address from the rooted one-edge join.
    ports = [
        (2969927,[124,305,186,274,96,72,14,123,245],5,6171),
        (2969929,[214,220,96,245,4,83,144,52],4,54355),
        (2834749,[222,76,224,228,110,131,160,18],2,16911),
        (2985971,[42,84,57,2,233,10,45,111],6,20681),
        (2834747,[14,116,96,118,69,17,33],5,79273),
        (2985973,[1711,2125],-1,3569),
        (2678699,[6,8,26,81,99,79,7],3,84527),
        (142324139,[102,148,48,151,225,202,142,5],3,360691),
        (1367,[110,44,48,36,11,80,30],1,23),
    ]
    check(primes|{1367}=={p for p,T,i,v in ports})
    def address(v):
        check(v>1 and v%2==1)
        w = [1-int(c) for c in reversed(bin(v-1)[2:])]
        # Evaluate the chain inversion sum by its recurrence.
        a = t = old = 0
        for b in w:
            if not b:
                t += a+old
            a,old = 2*a+b,b
        direct = 1+sum(2**(j-i-1)+(j==i+1) for i in range(len(w))
                       for j in range(i+1,len(w)) if w[i] and not w[j])
        check(w[0]==1 and w[-1]==0 and direct==1+t)
        return direct
    for p,T,i,v in ports:
        if i==-1:
            h,u = T
            check(h==address(u))
        else:
            check(strong(T))
            U = mass(T)
            h = U[-1]
            u = product_at_top(U,[w[i] for w in tails(reverse(T))])
        b = address(v)
        check(prime(p) and h*b+2*u*v==7*p and gcd(h,u)==gcd(b,v)==1)
        print("Sevenfold exact p,h,u,b,v,7p:",p,h,u,b,v,7*p)
    small = [34,176,243,39,137,144,187,9]
    check(strong(small) and mass(small)[-1]==7*23)
    print("Sevenfold of 23:",mass(small)[-1])


if __name__=="__main__":
    T = paley(11)
    walk_test(T)
    sevenfold(masks(T))
