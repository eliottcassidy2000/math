"""Exact target-first residue tests for tournament blocks, Python 3.10+."""
from itertools import product
from math import factorial, gcd, comb


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            q = 1
            while n % p == 0:
                n //= p
                q *= p
            yield p,q
        p += 1
    if n > 1:
        yield n,n


def apex(w):
    n = len(w)
    return tuple((1 << n)-(1 << (i+1)) + ((1-x) << n)
                 for i,x in enumerate(w)) + (sum(x << i for i,x in enumerate(w)),)


def relays(A,B):
    # Directed triangle A -> singleton -> B -> A.
    n = len(A)
    return tuple(r+(1<<n) for r in A)+(((1<<len(B))-1)<<(n+1),)+tuple(
        (r<<(n+1))+(1<<n)-1 for r in B)


def covers(rows):
    """Ordered nonempty covers by subset DP, independent of the word formulas."""
    n = len(rows)
    if n>=12 and rows==apex(tuple((rows[-1]>>i)&1 for i in range(n-1))):
        w = tuple((rows[-1]>>i)&1 for i in range(n-1))
        modulus = n**n*factorial(n)+1
        y = [word_value(w,z,modulus) for z in range(n+1)]
        ans = []
        while y:
            ans.append(y[0])
            y = [b-a for a,b in zip(y,y[1:])]
        return ans
    full = (1<<n)-1
    h = [0]*(full+1)
    a = [[0]*n for _ in h]
    for m in range(1,full+1):
        for i,R in enumerate(rows):
            if (m>>i)&1:
                s = m^(1<<i)
                a[m][i] = int(s==0)+sum(a[s][j] for j in range(n) if R&s&(1<<j))
        h[m] = sum(a[m])
    ans = [0,h[-1]]
    v = h
    for _ in range(2,n+1):
        u = [0]*len(h)
        for m in range(1,full+1):
            s = m
            while s:
                u[m] += h[s]*v[m^s]
                s = (s-1)&m
        v = u
        ans.append(v[-1])
    return ans


def slots(f,i):
    return sum(comb(i,j)*v for j,v in enumerate(f))


def word_value(w,z,m):
    """F(z) from all inversions, in linear time by accumulating their weights."""
    n = len(w)
    a = b = t = 0
    u = 1
    for x in w:
        t = z*(t+(1-x)*(a+b))%m
        a,b = ((z+1)*a+x*u)%m, ((z-1)*b+x*u)%m
        u = u*z%m
    return (z*u+t)%m


def increments(p,q,z,d):
    """Normalized response of a long switch, modulo q a power of p."""
    if z==1:
        return (1 if d==0 else 1+pow(2,-1-d,q)-pow(2,d-1,q)-int(d==1))%q
    y = pow(z,-1,q)
    ans = 0
    for r in (1+y,1-y):
        unit = r%p!=0
        if not unit:
            ans += pow(1-r,-1,q)
        if d:
            ans += (pow(r,-1-d,q) if unit else 0)-pow(r,d-1,q)
    return y*y*ans%q


def solve(A,r,p,q):
    """A x = r over a prime power. Pivots are units."""
    a = [row+[v] for row,v in zip(A,r)]
    t = len(a)
    cols = []
    i = 0
    for j in range(len(A[0])):
        k = next((k for k in range(i,t) if a[k][j]%p),None)
        if k is None:
            continue
        a[i],a[k] = a[k],a[i]
        u = pow(a[i][j],-1,q)
        a[i] = [u*v%q for v in a[i]]
        for k in range(t):
            if k!=i:
                a[k] = [(v-a[k][j]*b)%q for v,b in zip(a[k],a[i])]
        cols.append(j)
        i += 1
        if i==t:
            break
    check(i==t,('rank loss',p,A))
    return {j:a[i][-1] for i,j in enumerate(cols)}


def program(targets, parity, dyad=1, h2=1, free=(), left=(), right=()):
    """targets[p] = (q=p**e, desired F(1),...,F(t_p) as a list in slot two).
    parity is the order modulo 2. Optional dyad is a power of two for F(1).
    Realize these residues by a single strong chain-plus-apex word.
    """
    check(dyad>=1 and not dyad&(dyad-1) and h2%2 and parity in (0,1),'inputs')
    m,phi,width,buff = 1,1,0,dyad.bit_length()+3
    for p,(q,L) in targets.items():
        check(p>=3 and list(factors(q))==[(p,q)] and L,'prime powers')
        check(2*len(L)<p or (p==3 and len(L)==2),'dimension')
        m *= q
        phi *= q-q//p
        width = max(width,len(L))
        buff = max(buff,q.bit_length()+2)
    h = ((width+buff)//phi+1)*phi
    w = list(left or (1,))+list(free)
    def reserve(gap,d=0):
        w.extend([0]*buff)
        i = len(w)
        w.extend([0]*gap+[1])
        if d:
            w[i+d] = 1
        w.extend([1]*buff)
        return i,i+gap
    small = [reserve(gap) for gap in range(1,dyad.bit_length()-1)]
    banks = [[reserve(h,d) for _ in range(dyad*(m-1))] for d in range(width+1)] if m>1 else []
    end = list(right or (0,))
    w.extend([0]*((len(w)+len(end)+1-parity)%2))
    w.extend(end)
    n = len(w)+1
    check(n%2==parity,'order')
    def flip(x):
        i,j = x
        w[i],w[j] = 1,0
    error = (h2-word_value(w,1,dyad))%dyad
    for j,x in enumerate(small,1):
        if (error>>j)&1:
            flip(x)
    counts = [0]*(width+1)
    for p,(q,L) in targets.items():
        err = [(v-word_value(w,z,q))*pow(z,-n,q)%q for z,v in enumerate(L,1)]
        A = [[increments(p,q,z,d) for d in range(width+1)] for z in range(1,len(L)+1)]
        if p==3 and len(L)==2:
            y = (err[1]-A[1][0]*err[0])%q
            f = (A[1][1]-A[1][0]*A[0][1])%q
            check(y%3==0 and f%3==0,('parity',parity,L))
            v = (y//3)*pow(f//3,-1,q//3)%(q//3)
            sol = {0:(err[0]-A[0][1]*v)%q, 1:v}
        else:
            sol = solve(A,err,p,q)
        for j,c in sol.items():
            counts[j] += c*(m//q)*pow(m//q,-1,q)
    for bank,c in zip(banks,counts):
        for x in bank[:dyad*(c*pow(dyad,-1,m)%m)]:
            flip(x)
    check(w[0]==1 and w[-1]==0 and word_value(w,1,dyad)==h2%dyad,'dyadic')
    for p,(q,L) in targets.items():
        for i,t in enumerate(L,1):
            check(word_value(w,i,q)==t%q,('joint',p,q,i,t))
    return tuple(w)


def cyclic(P,C,i):
    return i*((C[i+1]-C[i])*P[i+1]+(3*C[i]-C[i+1]-C[i-1])*P[i]
              +(C[i-1]-C[i])*P[i-1])


def content(f):
    return gcd(*(factorial(i-1)*x for i,x in enumerate(f) if i))


def inverse(block,m,target,guards=((),())):
    """Return chronological construction, or None if arithmetically impossible.
    S = append singleton, W = cyclic enclosure with a one-apex controller.
    The final W may use extra sinks in that controller. No virtual subtraction.
    """
    check(m>=1,'positive modulus')
    f = covers(block)
    G = content(f)
    if target%gcd(m,G) or m%2==0 and target%2==0:
        return None
    odd = {p:q for p,q in factors(m) if p>2}
    dyad = m
    for q in odd.values():
        dyad //= q
    ps = [p for p,q in odd.items() if G%q]
    def first(p):
        return next(i for i in range(1,len(f))
                    if factorial(i-1)*slots(f,i)//G%p)
    steps = sum(first(p)-1 for p in ps)
    ops = []
    # Track unweighted evaluations modulo m, then recover b/G at each live prime.
    P = [slots(f,i)%m for i in range(steps+3)]
    def residue(i,p):
        b = factorial(i-1)*P[i]
        d = gcd(G,odd[p])
        check(b%d==0,(i,p,b,d))
        return b//d*pow(G//d,-1,p)%p

    for _ in range(steps+1):
        idx = {p:next(i for i in range(1,len(P)) if residue(i,p)) for p in ps}
        need = [p for p in ps if idx[p]>1]
        if not need:
            break
        stall = {p for p in need if p>3 and (2*idx[p]-1)%p==0}
        isodd = 3 in need or len(stall)==len(need)
        if isodd and idx.get(3)==1 and (residue(1,3)+residue(2,3))%3==0:
            ops.append(('S',(),0))
            P = [i*x%m for i,x in enumerate(P)]
        plans = {}
        for p in ps:
            size = (p-1)//2
            if p>=5 and (idx[p]==1 or (not isodd and p in stall)):
                vals = [1]*size
            else:
                vals = [i**(1 if isodd else 2)%p for i in range(1,size+1)]
            plans[p] = (p,vals)
        w = program(plans,int(isodd))
        ops.append(('W',w,0))
        C = [word_value(w,i,m) for i in range(len(P))]
        P = [0]+[cyclic(P,C,i)%m for i in range(1,len(P)-1)]
        for p in ps:
            j = idx[p] if idx[p]==1 or (not isodd and p in stall) else idx[p]-1
            check(all(residue(t,p)==0 for t in range(1,j)) and residue(j,p)!=0,
                  ('schedule',p,idx,j))
    # Last gate. An even sink chain makes the second slot count zero dyadically.
    plans = {}
    period = 2
    for p,q in odd.items():
        d = gcd(G,q)
        a = (target//d)*pow(2*(P[1]//d),-1,q//d)%(q//d)
        plans[p] = (q,[a,a])
        period *= q-q//p
    extra = period*((dyad.bit_length()+period-1)//period) if dyad>1 else 0
    h2 = target*pow(3*P[1]-P[2],-1,dyad)%dyad if dyad>1 else 1
    w = program(plans,0,dyad,h2,left=guards[0],right=guards[1])
    C = [word_value(w,i,m)*pow(i,extra,m)%m for i in range(3)]
    check((cyclic(P,C,1)-target)%m==0,('output',block,m,target,P,C))
    ops.append(('W',w,extra))
    return ops


def replay(block,ops,m):
    # Independently evolve slot-index values using their nonnegative cases.
    f = covers(block)
    P = [slots(f,i)%m for i in range(sum(a=='W' for a,w,k in ops)+2)]
    for tag,w,k in ops:
        if tag=='S':
            P = [i*v%m for i,v in enumerate(P)]
            continue
        Q = [word_value(w,i,m)*pow(i,k,m)%m for i in range(len(P))]
        nxt = [0]
        for i in range(1,len(P)-1):
            a,b,c = P[i-1:i+2]
            d,e,g = Q[i-1:i+2]
            nxt.append(i*(a*e+(b-a)*(g+e-d)+(c-2*b+a)*(g-e))%m)
        P = nxt
    return P[1]


def height_check(block,m,z,r):
    """Window test when the block already has its minimum local valuations."""
    f = covers(block)
    h,K = slots(f,1),slots(f,2)
    guards = ((1,)*r,(0,)*r)
    test = inverse(block,m,z,guards)
    check(len(test)==1,'initial block')
    _,w,s = test[0]
    n = len(w)
    scale = (K-h)*2**(s+1)*3**(n-2)
    for numer,den in [(1,1),(5,4),(3,1),(11,2),(9,1)]:
        def address(a,b):
            # The first bit is one. Remaining normalized tail lies in [0,1].
            bits = [1]
            a,b = a-b,2*b
            for _ in range(1,r):
                digit = int(3*a>=b)
                bits.append(digit)
                a,b = 3*a-digit*b,2*b
            return tuple(bits)
        u = address(min(numer,3*den),den)
        v = address(numer if numer>3*den else 1,3*den if numer>3*den else 1)
        _,w,s = inverse(block,m,z,(u,tuple(1-x for x in reversed(v))))[0]
        check(len(w)==n,n)
        a = word_value(w,1,2**(n+2))
        b = word_value(w,2,4**(n+2)) * 2**s
        H = (3*h-K)*a+(K-h)*b
        check((H-z)%m==0,'height residue')
        check(abs(H*den-scale*numer)*3**r<=40*den*scale*2**r,'height error')
    print('window modulus, guard, chain width',m,r,n)


def test():
    for n in range(1,7):
        for w in product(range(2),repeat=n):
            f = covers(apex(w))
            for z in range(1,n+3):
                check(slots(f,z)==word_value(w,z,10**16),(w,z))
    for a in range(1,4):
        for b in range(1,4):
            for w in product(range(2),repeat=a+b):
                T,U = apex(w[:a]),apex(w[a:])
                f,g,h = (covers(Q) for Q in (T,U,relays(T,U)))
                P = [slots(f,i) for i in range(7)]
                C = [slots(g,i) for i in range(7)]
                for i in range(1,6):
                    check(slots(h,i)==cyclic(P,C,i),(w,a,i))
    print('subset DP checks passed')
    for p in range(3,102,2):
        if list(factors(p))!=[(p,p)]:
            continue
        t = (p-1)//2
        A = [[increments(p,p,z,d) for d in range(t+1)] for z in range(1,t+1)]
        solve(A,[1]*t,p,p)
    print('full rank through 101')
    for p in (3,5,7):
        t = (p-1)//2
        for parity in (0,1):
            for v in product(range(p),repeat=t):
                program({p:(p,list(v))},parity)
        print('all tagged vectors',p,2*p**t)
    for q in (3,9,27):
        for a in range(q):
            for b in range(a%3,q,3):
                program({3:(q,[a,b])},0)
    for p,q in [(5,25),(7,49),(11,121),(13,13),(17,17),(23,23)]:
        program({p:(q,[i*i+23 for i in range((p-1)//2)])},1,free=(1,1,0,1))
    program({3:(9,[2,4]),5:(5,[2,3]),7:(7,[0,4,3])},1)
    print('higher and mixed slot targets passed')
    S,T = (0,),apex((1,0))
    F = (44,53,56,50,33,0)
    for A in (S,T,apex((1,0,0)),F,apex((1,0,0,0))):
        G = content(covers(A))
        for m in (1,2,3,5,7,8,9,25,27,35,65,91,105,72):
            t = G*23
            o = inverse(A,m,t)
            check(replay(A,o,m)==t%m,('test',A,m))
    check(inverse(T,9,5) is None and inverse(S,6,2) is None,'hostiles')
    A = apex(tuple(map(int,'10001110110110')))
    check(content(covers(A))==5 and inverse(A,75,23) is None,'stall')
    o = inverse(A,75,115)
    check([t for t,w,s in o]==list('SWWW') and replay(A,o,75)==40,'stall repair')
    print('stall and repair',[(t,len(w),s) for t,w,s in o])
    height_check(F,5,23,50)
    height_check(F,15,61,60)
    height_check(F,8,23,37)


if __name__=='__main__':
    test()
