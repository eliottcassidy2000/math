"""Exact checks for torus-eleven-cycle.md and torus-eleven-integer-lifts.md."""
from collections import Counter
from itertools import accumulate, combinations, product
from math import comb, gcd, isqrt


def require(result):
    if not result:
        raise ArithmeticError("certificate failed")


def T(x):
    return x*(x+1)//2


def norm_index(x, n):
    return min(x % n, (-x) % n)


def geometry():
    n = 11
    kernel = {(a,b) for a,b in product(range(n), repeat=2)
              if (2*a+7*b) % n == (3*a+5*b) % n == 0}
    require(kernel == {(2*j % n, j) for j in range(n)})
    norms = [norm_index(2*j,n)**2+norm_index(j,n)**2 for j in range(1,6)]
    require(norms == [5,20,34,25,26])
    # A facet has uniform signs on all sampled vertices outside it.
    facets = []
    for f in combinations(range(n),4):
        signs = {sum(x < y for y in f) % 2 for x in range(n) if x not in f}
        if len(signs) == 1:
            facets.append(frozenset(f))
    edges = [{i,(i+1)%n} for i in range(n)]
    require(set(facets) == {frozenset(a|b) for a,b in combinations(edges,2)
                            if a.isdisjoint(b)})
    incidence = [sum({0,i} <= f for f in facets) for i in range(1,6)]
    require(incidence == [9,3,4,4,4])
    print("Torus points, facets, pair incidences, scaled distances squared:",
          len(kernel),len(facets),incidence,norms)
    print("Fermat residues at indices 0..8:", [((pow(2,2**i,11)+1)%11) for i in range(9)])


def arc_test(distances,n):
    a,b,c = distances
    twice = (a+b-c, b+c-a, c+a-b)
    if any(v <= 0 or v%2 for v in twice):
        return False
    x,y,z = (v//2 for v in twice)
    arcs = []
    for num,den in ((z*x,y),(x*y,z),(y*z,x)):
        t = isqrt(num//den)
        if t*t*den != num:
            return False
        arcs.append(t)
    return sum(arcs) == n


def floor_checks():
    for n in range(3,152,2):
        r, box = (n-1)//2, (n-1)*(n-2)
        t = box//2
        # Inverse-cubic columns, directly from the changing integer cube root.
        columns = [0]*n
        x = 0
        for y in range(1,box+1):
            while (x+1)**3 <= n*y:
                x += 1
            columns[x] += 1
        for x in reversed(range(n-1)):
            columns[x] += columns[x+1]
        rows = []
        for j in range(1,r+1):
            a = j**3//n+(n-j)**3//n
            b = sum(i*j//n+i*(n-j)//n for i in range(1,n))
            h = columns[j]+columns[n-j]
            d = (j-1)*(n-j-1)
            delta = int(j**3 % n == 0)
            require((a,b,h) == (2*t-3*d+delta,t+gcd(j,n)-1,2*t+3*d+delta))
            require((a == h) == (j == 1))
            require((a+h == 4*b) == (len({j*i % n for i in range(n)}) == n))
            require(a-delta == 2*T(r)+6*T(r-j))
            rows.append((a,b,h,d))
        R = [0]+[row[3]+n-1 for row in rows]
        R += R[:0:-1]
        require(all(2*R[j]-R[j-1]-R[(j+1)%n] == 2-2*n*(j==0) for j in range(n)))
        if n <= 31:
            real = {(R[a],R[b],R[n-a-b]) for a in range(1,n) for b in range(1,n-a)}
            observed = {tri for tri in product(R[1:r+1],repeat=3) if arc_test(tri,n)}
            require(real == observed)
        if all(gcd(j,n)==1 for j in range(1,r+1)):
            base = (n-1)*(n-2)
            require(tuple(map(sum,zip(*[row[:3] for row in rows])))==
                    tuple(base*x//4 for x in (n+1,n-1,3*n-5)))
        if n in (9,11,15):
            print("n, totals, generators, boundary pairs:", n,
                  tuple(map(sum,zip(*[row[:3] for row in rows]))),
                  [j for j,(a,b,h,d) in enumerate(rows,1) if a+h==4*b],
                  [j for j in range(1,r+1) if j**3%n==0])
        if n == 11:
            require(not arc_test((10,10,10),11))
            for j,(a,b,h,d) in enumerate(rows,1):
                direct = sum(x < j < y for x,y in combinations(range(1,11),2))
                require(d == direct)
                print("j, A, B, H, crossings, R:",j,a,b,h,d,R[j])
    print("All odd n from 3 to 151 passed, triangle iff through 31")


def coefficients(cap):
    a = [0,1]+[0]*(cap-1)
    for step in (1,11):
        for k in range(step,cap+1,step):
            for _ in range(2):
                for n in range(cap,k-1,-1):
                    a[n] -= a[n-k]
    return a


def modular():
    a = coefficients(330)
    residues = {i*i%11 for i in range(1,11)}
    require(residues == {1,3,4,5,9})
    first = [next((i,t) for i,t in enumerate(a) if i%11 == r and t) for r in range(11)]
    odd = {}
    for i,t in enumerate(a):
        if t%2:
            odd.setdefault(i%11,(i,t))
    require(max(i for i,t in first)==30 and set(odd)==residues|{0})
    require(max(i for i,t in odd.values())==31)
    require(all(a[11*i]==a[i] for i in range(31)))
    print("First nonzero by residue:",first)
    print("First odd by residue:",sorted(odd.items()))
    words = {}
    for w in product((0,1),repeat=5):
        if any(w[i] and w[i-1] for i in range(5)):
            continue
        read = lambda v: sum(b*4**(4-i) for i,b in enumerate(v))%11
        x = read(w)
        require(read(w[1:]+w[:1]) == 4*x%11)
        require((sum(w)==1) == (x in residues))
        words[x] = w
    require(len(words)==11)
    # Direct polynomial expansion of the actual 12-point permutation determinant.
    perm = [(i+1)%11 for i in range(11)]+[11]
    det = [0]*13
    for bits in product((0,1),repeat=12):
        cols = [perm[i] if b else i for i,b in enumerate(bits)]
        if len(set(cols)) < 12:
            continue
        inversions = sum(i>j for i,j in combinations(cols,2))
        det[sum(bits)] += (-1)**(sum(bits)+inversions)
    require(det == [1,-1]+[0]*9+[-1,1])
    print("Golden words:",len(words),"det(I-tP):",det)


def signature(c):
    # Power basis 1,...,zeta^9, plus total mass.
    return tuple(x-c[-1] for x in c[:-1]),sum(c)


def inverse(u,m):
    d,r = divmod(m-sum(u),11)
    if r:
        return None
    return tuple(x+d for x in u+(0,))


def integer_tests():
    bad = (-2,)+(0,)*9
    require(min(inverse(bad,9)) == -1 and min(inverse(bad,20))==0)
    for m in range(33):
        q,r = divmod(m,11)
        require(11*T(q)+r*(q+1)==sum(1+i//11 for i in range(m)))
    for j in range(1,11):
        intervals = 0
        for S in combinations(range(11),j):
            c = tuple(int(i in S) for i in range(11))
            require(inverse(*signature(c))==c)
            require(11*sum(x*x for x in c)-sum(c)**2==j*(11-j))
            boundary = sum((c[i]-c[i-1])**2 for i in range(11))
            one_arc = any(set(S)=={(a+i)%11 for i in range(j)} for a in range(11))
            require((boundary==2)==one_arc)
            intervals += one_arc
        require(intervals==11)
    print("Trace minima: all 2046 nonempty proper subsets, 11 intervals at every size")


def rotate(c,b):
    return tuple(c[i-b] for i in range(len(c)))


def energy(c,j):
    return sum((v-c[i-j])**2 for i,v in enumerate(c))


def integrated(p):
    squares = {i*i%p for i in range(1,p)}
    chi = (0,)+tuple(1 if i in squares else -1 for i in range(1,p))
    s = tuple(accumulate(chi))
    return tuple(v-min(s) for v in s),tuple(max(s)-v for v in s)


def rigidity():
    masses = {5:(5,5), 7:(7,7), 11:(11,22), 13:(26,26), 17:(34,34),
              19:(38,38), 23:(69,46)}
    require(set(masses)=={n for n in range(2,100) if n%2 and
                          (n*n-1)%12==0 and 24*n>=n*n-1})
    for p in range(3,152,2):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        pair = integrated(p)
        for c in pair:
            require(all(energy(c,j)==j*(p-j) for j in range(p)))
            require(all(sum(comb(i,k)*x for i,x in enumerate(c))%p==0
                        for k in range((p-3)//2)))
        if p in masses:
            require(tuple(map(sum,pair))==masses[p])
            count = p*sum(sum(c)<=p and sum(c)%p==0 for c in pair)
            print("p, minimum masses, number at mass p:",p,masses[p],count)
    c = integrated(11)[0]
    require(c==(0,1,0,1,2,3,2,1,0,1,0))
    orbit = {rotate(c,b) for b in range(11)}
    for b in range(11):
        v = rotate(c,b)
        require([i for i in range(11) if v[i]==v[i-1]]==[b])
        for a in range(11):
            reflected = rotate(c,(a-b)%11)
            require(all(reflected[(a-i-1)%11]==x for i,x in enumerate(v)))
    # All weak compositions of 11 in 11 parts, via bars in 21 positions.
    counts = [0]*5
    witnesses = set()
    direct = set()
    for bars in combinations(range(21),10):
        cuts = (-1,)+bars+(21,)
        v = tuple(b-a-1 for a,b in zip(cuts,cuts[1:]))
        counts[0] += 1
        if energy(v,1)!=10:
            continue
        counts[1] += 1
        if all(energy(v,j)==j*(11-j) for j in range(2,6)):
            direct.add(v)
        for k in (1,2,3):
            if sum(comb(i,k)*x for i,x in enumerate(v))%11:
                break
            counts[k+1] += 1
        else:
            witnesses.add(v)
    require(counts==[352716,4400,286,99,11])
    require(witnesses==direct==orbit)
    print("Mass 11, then energy, then moments 1,2,3:",counts)
    # Recover both torus coordinates by polynomial rotation mod Phi_11.
    a = coefficients(11)
    for k in (1,2,11):
        require(a[k]=={1:1,2:-2,11:1}[k])
        def component(v,shift):
            terms = [0]*11
            for i,x in enumerate(v):
                terms[(k*i+shift)%11] += a[k]*x
            return signature(terms)[0]
        require(any(component(c,0)))
        for b in range(11):
            require(component(rotate(c,b),0)==component(c,k*b))
    print("Verified normalized modes 1,2,11 in the cyclotomic power basis")


def walk_contrasts():
    c = integrated(11)[0]
    Q = [i for i,v in enumerate(c) if v>c[i-1]]
    w = [[int(i==b) for b in range(11)] for i in range(11)]
    a = coefficients(3**7)
    prev,current = 0,1
    for k in range(1,41):
        w = [[sum(w[i-j][b] for j in Q) for b in range(11)] for i in range(11)]
        require(all(sum(row)==5**k for row in w))
        require(current%3!=0)
        if k<=8:
            require(a[3**(k-1)]==current)
        for i in range(11):
            for b in range(11):
                require(w[i][b]-w[b][i]==current*(c[i-b]-c[(i-b-1)%11]))
        prev,current = current,-current-3*prev
    print("Every walk contrast through length 40, direct eta coefficients at 3^0..3^7:",
          [a[3**k] for k in range(8)])


def paley_lifts():
    square = {i*i%11 for i in range(1,11)}
    chi = lambda x: 0 if x%11==0 else 1 if x%11 in square else -1
    def lift(y):
        require(sum(y)==0)
        Hy = [sum(chi(i-j)*a for j,a in enumerate(y)) for i in range(11)]
        require(all((a-b)%2==0 for a,b in zip(y,Hy)))
        x = [(a-b)//2 for a,b in zip(y,Hy)]
        require(2*sum(a*a-a*b+3*b*b for a,b in zip(x,y)) == 11*sum(a*a for a in y))
        return list(zip(x,y))
    for i in range(11):
        col = lift([chi(j-i) for j in range(11)])
        require(col==[(5,0) if j==i else (0,1) if (j-i)%11 in square else (-1,-1)
                      for j in range(11)])
    # A complete set of even masks and their F4 images.
    weights = Counter()
    for y in product((0,1),repeat=10):
        word = lift([*y,-sum(y)])
        # Expand alpha as a sum of powers before evaluating each mode.
        for r in square|{0}:
            sums = [0]*11
            for j,(a,b) in enumerate(word):
                sums[r*j%11] += a
                for q in square:
                    sums[(r*j+q)%11] += b
            require(len(set(sums))==1)
        weights[sum(a%2!=0 or b%2!=0 for a,b in word)] += 1
    require(weights == {0:1,6:165,7:165,8:165,9:330,10:165,11:33})
    counts = Counter()
    signed = []
    for positive in combinations(range(1,11),5):
        y = [0]+[1 if i in positive else -1 for i in range(1,11)]
        lift(y)
        if all(y[j]==-y[-j] for j in range(1,6)):
            s = tuple(accumulate(y))
            if sum(s)%11==0:
                signed.append((set(positive),sum(s)-11*min(s)))
        counts[sum(i in positive and 11-i in positive for i in range(1,6))] += 1
    require(signed==[(square,11),(set(range(1,11))-square,22)])
    require(counts == {0:32,1:160,2:60})
    print("F4 weight enumerator:",sorted(weights.items()))
    print("Minimum lifts above one top mask:",sorted(counts.items()),"total",sum(counts.values()))


if __name__ == "__main__":
    geometry()
    floor_checks()
    modular()
    integer_tests()
    rigidity()
    walk_contrasts()
    paley_lifts()
