"""Residue control on the four-contact area trade. Exact rational matrix tests."""
from functools import lru_cache, reduce
from itertools import product
from math import comb, gcd
import sympy as sp
from chan_pak_eight_vertex_area import area, balance, prefix_vectors
from chan_pak_two_apex_prefix_transport import ext, total

I = sp.eye(24)
O = sp.zeros(24)
M = [sp.Matrix([ext(tuple(int(i==k) for i in range(24)), j)
                for k in range(24)]) for j in range(4)]
Z = M[0]
F = sp.Matrix([total(tuple(int(i==k) for i in range(24))) for k in range(24)])
P = prefix_vectors()
R = {i: Z**2 * reduce(lambda a,b:a*b, [(Z-j*I)/(i-j) for j in (1,2,3) if j!=i])/i**2
     for i in (1,2,3)}


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def coefficients(u):
    a = (0,)+u+(0,)
    return tuple(x-y for x,y in zip(a,a[2:]))


def prefix_repair(w):
    """Keep the first row. The sole mark is the cut in the second row."""
    delta = area(w)
    c = coefficients(tuple(d>>1 for d in w))
    for i in range(len(w)+1):
        if delta == 0:
            return tuple(x^1 for x in w[:i])+w[i:], i
        if i < len(w):
            delta += c[i]*(1-2*(w[i]&1))
    raise ArithmeticError(('unbalanced',w))


def ways(n,p,q):
    return (comb(p,q) << (n-p)) if 0 <= q <= p else 0


def least(n):
    p = n - int(n%4==1)
    return ways(n,p,p//2)


def conditional(word,rank=None):
    """Rank successful second rows, or replace one by its unranking."""
    c = coefficients(tuple(x>>1 for x in word))
    n,p,q = len(word),sum(map(abs,c)),c.count(-1)
    decoding = rank is not None
    if decoding:
        check(0 <= rank < ways(n,p,q),'range')
    else:
        rank = 0
    out = []
    for d,b in zip(word,c):
        n,p = n-1,p-abs(b)
        zero = ways(n,p,q-(b<0))
        bit = int(rank>=zero) if decoding else d&1
        if bit:
            rank += -zero if decoding else zero
        q -= int((b>0 and bit) or (b<0 and not bit))
        out.append((d&2)+bit)
    check(q==0 and (not decoding or rank==0), 'rank')
    return tuple(out) if decoding else rank


def encode_row(w):
    n,k = len(w),0
    while (least(n+k)<<k) < 1<<n:
        k += 1
    v = sum((x&1)<<i for i,x in enumerate(w))
    extra = tuple(((v>>j)&1)*2 for j in range(k))
    return conditional(w+extra,v>>k)


def decode_row(w,n):
    k = len(w)-n
    v = (conditional(w)<<k) + sum((d>>1)<<j for j,d in enumerate(w[n:]))
    check(v<1<<n,'not a payload')
    return tuple((d&2)+((v>>i)&1) for i,d in enumerate(w[:n]))


def test_rows():
    for n in range(9):
        counts = {}
        for w in product(range(4),repeat=n):
            u = tuple(d>>1 for d in w)
            y,i = prefix_repair(w)
            check(area(y)==0 and tuple(d^1 for d in y[:i])+y[i:]==w,w)
            z = encode_row(w)
            check(area(z)==0 and tuple(d>>1 for d in z[:n])==u and
                  decode_row(z,n)==w,(w,z))
            if not area(w):
                counts[u] = counts.get(u,0)+1
        check(len(counts)==1<<n and min(counts.values())==least(n),n)
        for u,t in counts.items():
            c = coefficients(u)
            check(t==ways(n,sum(map(abs,c)),c.count(-1)),u)
    print('conditional count, prefix repair and rank inversion through 8')


def powers(keep,k):
    return sum((sp.Rational(i)**k*R[i] for i in keep),O)


def pulse(keep,d,i=0):
    return powers(keep,i)*(M[d]-Z)*powers(keep,-i-1)


def mod(x,m):
    return int(sp.numer(x))*pow(int(sp.denom(x)),-1,m)%m


def basis3():
    rows = {}
    todo = [P[0]]
    while todo:
        v = tuple(x%3 for x in todo.pop())
        for j in sorted(rows):
            v = tuple((a-v[j]*b)%3 for a,b in zip(v,rows[j]))
        if any(v):
            j = next(i for i,x in enumerate(v) if x)
            rows[j] = tuple(v[j]*x%3 for x in v)
            todo.extend(ext(rows[j],d) for d in range(4))
    return sp.Matrix(list(rows.values()))


def identities():
    check(Z**2*(Z-I)*(Z-2*I)*(Z-3*I)==O, 'minimal relation')
    # Each interposed spectral power belongs to the span of these three.
    G = [Z**t for t in (2,3,4)]
    for d,bound in [(1,3),(2,3),(3,5)]:
        A = M[d]-Z
        test = [G[0]*A]
        for _ in range(bound-1):
            test = [t*g*A for t in test for g in G]
        check(all(t*G[0]==O for t in test), ('all phases',d))
    for l in [(1,2,3),(1,2),(1,3)]:
        e = powers(l,0)
        check(e**2 == e and powers(l,-1)*Z==e,l)
        u = [pulse(l,1,i) for i in range(3)]
        for A,B,C in product(u,repeat=3):
            check(A*B*C==O, ('three',l))
        check(pulse(l,2)**3==O and pulse(l,3)**5==O, ('powers',l))
    l = (1,2,3)
    t = [pulse(l,1,i) for i in range(3)]
    coeffs = []
    for i in (1,2):
        v = (t[0]*t[i]-t[i]*t[0])*F
        a,b = v[2],v[12]
        coeffs.append((a,b))
        V = sp.zeros(24,1)
        for j in (2,4,8,10,13,19):
            V[j] = a
        for j in (12,18):
            V[j] = b
        for j in (8,10):
            V[j] -= b
        check(V==v,i)
    check(sp.Matrix(coeffs).det()==sp.Rational(5,144),coeffs)
    A = basis3()
    check(A.rows==7, A.rows)
    V = pulse((1,2),2)
    for i,want in [(1,2),(2,0)]:
        v = V**i*F
        check(mod((sp.Matrix([P[0]])*v)[0],3)==want,i)
        for B in M:
            check(all(mod(x,3)==0 for x in A*(B-I)*v),i)
    l = (1,3)
    check(all(sp.denom(x)%2 for k in (-1,0) for x in powers(l,k)),'two')
    check(all(pulse(l,1,i)==O for i in range(3)) and pulse(l,2)==O,'silent')
    V = pulse(l,3)
    check(V**2==O,'doubling')
    v = V*F
    check(Z*v==v and {j:x for j,x in enumerate(v) if x}==
          {0:-1,6:-1,7:1,12:-1,18:-1,19:1},'v')
    for i,d in [(1,{6,13,19}),(2,{1,7,18})]:
        check((M[i]-Z)*v == sp.Matrix([int(j in d) for j in range(24)]),i)
    print('commutator columns',coeffs,'dimension modulo 3', A.rows)


def filters():
    # Ratios of nonzero eigenvalues give a recurrence of order at most seven.
    f = (-6,25,-32,12)
    g = (-4,16,-19,6)
    for modes in [(1,2),(1,2,3)]:
        T = [pulse(modes,1,i) for i in range(11)]
        C = [(T[0]*t-t*T[0])*F for t in T]
        for j in range(1,11):
            a = sp.Rational(2)**j
            b = sp.Rational(3,2)**j
            B = -(a-1/a)/2
            A = -B-((b-1/b)/6 if len(modes)==3 else 0)
            col = sp.zeros(24,1)
            for i in (2,4,8,10,13,19):
                col[i] = A
            for i in (12,18):
                col[i] = B
            for i in (8,10):
                col[i] -= B
            check(C[j]==col,(modes,j))
        for j in range(1,8):
            Y = sum((a*C[j+i] for i,a in enumerate(f)),sp.zeros(24,1))
            H = sum((a*C[j+i] for i,a in enumerate(g)),sp.zeros(24,1))
            check(Y[12]==-6*2**j and Y[2]==-Y[12],j)
            want = sp.Rational(5,6)*sp.Rational(3,2)**j if len(modes)==3 else 0
            check(H[12]==0 and 2*H[2]==want,j)
    W = pulse((1,3),3)
    check(W*Z==Z*W==W, 'dyadic compression')
    for k in range(1,7):
        Q = {sum(v*(3**j)*(2**(k-1-j)) for j,v in enumerate(d))
             for d in product((-2,-1,0,1,2),repeat=k)}
        check(all(x in Q for x in range(3**(k-1)+1)),k)
    print('both filters and small signed-digit covers verified')


def prep(w,m):
    # A fixed number of sites for each modulus. A finite search in place of CRT.
    y = reduce(ext,w+(0,0),P[0])
    rem = m
    for i in (2,3,5,7):
        while rem%i==0:
            rem //= i
    for v in range(rem):
        head = tuple(map(int,format(v,'0%db'%rem.bit_length()).replace('1','2')))
        for a,b in product((0,2),repeat=2):
            extra = head+(0,0,a,0,0,1,0,b,0,0)
            z = reduce(ext,extra,y)
            p = sum(z[j] for j in (2,4,8,10))
            r = z[8]+z[10]
            if (gcd(p,rem)==1 and (4*p+(105-r)*3)%5 and
                    (-210+z[7]+z[19])%4==2):
                return (0,0)+extra
    raise ArithmeticError(('prep',m,w))


def phi(m):
    return sum(gcd(i,m)==1 for i in range(m))


def split(m):
    a,b = 1,1
    while m%2==0:
        a,m = a*2,m//2
    while m%3==0:
        b,m = b*3,m//3
    return a,b,m


def recipe(z,m,target):
    a,b,r = split(m)
    h = 105
    p = sum(z[j] for j in (2,4,8,10))
    k = z[8]+z[10]
    x = sp.Matrix([z])
    # 2r pairs of 1 blocks. Each pair i has one phase 0 and one phase i.
    if r>1:
        l = (1,2,3)
        e = powers(l,0)
        t = [pulse(l,1,i) for i in range(3)]
        def base(i):
            d = (e+t[i])*(e+t[0])-e
            return e+r*d+comb(r,2)*d*d
        u0 = mod((x*base(1)*base(2)*F)[0],r)
        d1,d2 = [mod((x*(t[0]*t[i]-t[i]*t[0])*F)[0],r) for i in (1,2)]
        check(gcd(gcd(d1,d2),r)==1, (d1,d2,r,p,k,h))
        u,v = next((u,v) for u in range(r) for v in range(r)
                   if (u0+u*d1+v*d2-target)%r==0)
    else:
        u=v=0
    n2 = n3 = 0
    if b>1:
        l = (1,2)
        e = powers(l,0)
        t = [pulse(l,1,i) for i in range(3)]
        A = e
        for i, count in [(1,u),(2,v)]:
            for i1,i2,c in [(0,i,count),(i,0,r-count)]:
                d = (e+t[i1])*(e+t[i2])-e
                A = A*(e+c*d+comb(c,2)*d*d)
        d = pulse(l,2)
        q0,q1,q2 = [mod((x*A*op*F)[0],b) for op in (e,d,d**2)]
        check(q1%3==2 and q2%3==0, (q1,q2))
        n2 = next(j for j in range(0,r*b,r) if
                  (q0+j*q1+comb(j,2)*q2-target)%b==0)
    if a>1:
        l = (1,3)
        q0,q1 = [mod((x*op*F)[0],a) for op in (powers(l,0),pulse(l,3))]
        n3 = next(j for j in range(0,3*m,3*r*b) if (q0+j*q1-target)%a==0)
    return u,v,n2,n3


def encode(w,m,target):
    extra = prep(w,m)
    u,v,n2,n3 = recipe(reduce(ext,w+extra,P[0]),m,target)
    a,b,r = split(m)
    L = 12*phi(m)
    for c in w+extra:
        yield c
    def block(d,i):
        return (0,)*(L+i)+(d,)+(0,)*(L-i-1)
    for i,count in [(1,u),(2,v)]:
        for j in range(r):
            for phase in ((0,i) if j<count else (i,0)):
                yield from block(1,phase)
    for j in range(b*r):
        yield from block(2*(j<n2),0)
    for j in range(3*m):
        yield from block(3*(j<n3),0)


def actual(w,m,target):
    seq = tuple(encode(w,m,target))
    check(seq[-2:]==(0,0) and area(seq)==0,'area')
    def count(y):
        for x in seq:
            y = tuple(t%m for t in ext(y,x))
        return total(y)%m
    check(tuple(map(count,P))==(target%m,(target+2)%m),(w,m,target))
    return len(seq)


def digits32(n,k):
    if k <= 2:
        return next(d for d in product(range(-2,3),repeat=k)
                    if sum(x*3**i*2**(k-1-i) for i,x in enumerate(d)) == n)
    d = next(v for v in ((0,1,2) if n>=0 else (0,-1,-2))
             if (n-v*2**(k-1))%3==0)
    return (d,)+digits32((n-d*2**(k-1))//3,k-1)


def compressed(w,m,target):
    """Return length and nonzero positions in the suffix, including the 00 guards."""
    check(m>=1 and target%2==1,'parameter')
    a,b,r = split(m)
    k = m.bit_length()+1
    L = 12*phi(m)
    while L < k+10+m.bit_length():
        L *= 2

    @lru_cache(None)
    def advance(t):
        if t < 2:
            A = I if t == 0 else Z
        else:
            # Common denominator 36 clears all three projectors.
            A = sum((pow(i,t,36*m)*(36*R[i]) for i in R),O)/36
            check(all(x.is_integer for x in A), ('zero transition',t))
        return [[(j,int(x)%m) for j,x in enumerate(A.row(i)) if x%m]
                for i in range(24)]

    def zeros(y,t):
        if not t:
            return y
        z = [0]*24
        for i,ls in enumerate(advance(t)):
            if y[i]:
                for j,x in ls:
                    z[j] += y[i]*x
        return tuple(v%m for v in z)

    def run(y,events,end):
        start = 0
        for pos,d in events:
            check(start<=pos and pos<end,(start,pos,end))
            y = ext(zeros(y,pos-start),d)
            start = pos+1
        return zeros(y,end-start)

    v = [int(x) for x in pulse((1,3),3)*F]
    x = reduce(ext,w,P[0])
    def slope(y):
        return sum(q*u for q,u in zip(v,y))

    init = next(((0,0,1,0,d,0,0) for d in (0,2)
                 if slope(reduce(ext,(0,0,1,0,d,0,0),x))%4==2))
    prefix = [(i,d) for i,d in enumerate(init) if d]
    rem = r
    for p in (5,7):
        while rem%p==0:
            rem //= p
    size = rem.bit_length()
    gap = m.bit_length()+6
    start = len(init)+a*(gap+1)+gap
    stop = start+size*(2*L+1)+5*2*L
    # Reversing the order (j,0) to (0,j) contributes +C_j.
    f,g = (-6,25,-32,12),(-4,16,-19,6)
    groups = []
    for which,coeff in enumerate((f,g)):
        for j in range(1,k+1):
            for off,c in enumerate(coeff):
                for sign in ([1] if not which else [1,-1]):
                    cap = 9*((abs(c)*(1+which)+8)//9)
                    groups.append((which,j-1,j+off,sign,c,cap))
    length = stop+4*L*sum(row[-1] for row in groups)
    baseline = total(zeros(reduce(ext,init,x),length-len(init)))
    j3 = next(j for j in range(a) if
              (baseline+j*slope(reduce(ext,init,x))-target)%a==0)
    prefix += [(len(init)+gap+j*(gap+1),3) for j in range(j3)]
    found = False
    for num in range(rem):
        head = prefix+[(start+i*(2*L+1)+2*L,2)
                       for i in range(size) if num>>(size-i-1)&1]
        for count in range(6):
            pre = head+[(start+size*(2*L+1)+i*2*L+L,2) for i in range(count)]
            y = run(x,pre,stop)
            p = sum(y[i] for i in (2,4,8,10))
            D = 105-y[8]-y[10]-2*p
            if gcd(p,r)!=1 or (r%5==0 and D%5==0):
                continue
            if b>1 and (total(y)-target)%3:
                continue
            found = True
            break
        if found:
            break
    check(found,(m,'preparation'))

    def orders(first,second):
        for which,j,phase,sign,c,cap in groups:
            use = max(0,sign*(second if which else first)[j])*abs(c)
            check(use<=cap,cap)
            for i in range(cap):
                if (sign*c>0)==(i<use):
                    yield 0
                    yield phase
                else:
                    yield phase
                    yield 0

    def finish(first,second):
        return pre+[(stop+i*2*L+L+phase,1)
                    for i,phase in enumerate(orders(first,second))]

    base = total(run(x,finish([0]*k,[0]*k),length))
    y0 = target-base
    r1 = r
    while gcd(r1,D)>1:
        r1 //= gcd(r1,D)
    r2 = r//r1
    den = 3 if b>1 else 1
    check(y0%den==0 and y0%a==0, (m,y0))
    m1 = r1*b//den
    val = (y0//den)*pow((-12*D)//den,-1,m1)%m1
    first = [(val>>i)&1 for i in range(k)]
    err = y0+12*D*val
    weight = 5*p*3*pow(6*2**k,-1,r2)%r2
    val2 = r1*(err*pow(weight*r1,-1,r2)%r2)
    second = digits32(val2,k)
    events = finish(first,second)
    check(all(j-i>1 for (i,d),(j,e) in zip(events,events[1:])), 'isolated')
    check(events[0][0]>=1 and events[-1][0]+3<=length, 'guard')
    for i,initial in enumerate(P):
        got = total(run(reduce(ext,w,initial),events,length))
        check((got-target-2*i*(1-area(w)))%m==0,(m,target,got,i))
    return length,events


if __name__=='__main__':
    test_rows()
    identities()
    filters()
    for i, m in enumerate((1,2,3,4,5,7,8,9,10,11,12,13,17,25,27,35,64,90)):
        w,_ = balance(tuple((i*i+j*7+j//3)%4 for j in range(13)))
        print('modulus, number of letters',m,actual(w,m,2*i+1))

    for m in (2,9,17,25,77,119,2295,87360,65537):
        w,_ = prefix_repair((3,1,2,3,3,1,2,1,2,3))
        length,events = compressed(w,m,23)
        print('compressed',m,length,len(events))

    import random
    rng = random.Random(345)
    for m in (1,4,6,8,10,11,13,16,27,45,49,105,121,143,385,2025,4680,1010625):
        w,_ = balance(tuple(rng.randrange(4) for _ in range(rng.randrange(1,60))))
        target = 2*rng.randrange(m)+1
        length,events = compressed(w,m,target)
        print('varied',m,target,length,len(events))

    for w in [(2,3,1), (1,3,2), (2,3), (1,3,2)*11, (2,3,1)*19]:
        length,events = compressed(w,18*5*17,61)
        print('preserved gain',2*(1-area(w)),length,len(events))
