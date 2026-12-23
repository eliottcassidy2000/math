"""Alternating path endpoints, pivot to the diagonal and one-row coding."""
from itertools import product
from math import comb
from chan_pak_eight_vertex_area import ROWS, MASKS, prefix_vectors, stats, resp, ext
from chan_pak_terminal_guard_interpolation import sig, core, join, endpoints, guard
from chan_pak_terminal_scale_dichotomy import diagonal, reverse_prefix


def det(x,y):
    return x[0]*y[1]-x[1]*y[0]


def kernel(t):
    rows,a,b = t  # loss masks
    d = endpoints(tuple(rows))
    n = len(rows)
    h = [sum(t.values()) for t in d]
    h[0] = 1
    m = [[0]*n for _ in rows]
    for s,paths in enumerate(d):
        z = h[-1-s]*(-1)**s.bit_count()
        for (i,j),v in paths.items():
            m[i][j] += v*z
    x = [(1-(a>>i&1),1-(b>>i&1)) for i in range(n)]
    def weights(v):
        return tuple(sum(e*t for e,t in zip(v,b)) for b in zip(*x)) if x else (0,0)
    f = weights([-sum(t) for t in zip(*m)])
    l = weights([-sum(t) for t in m])
    area = sum(det(x[i],x[j])*z for i,y in enumerate(m) for j,z in enumerate(y))
    return h[-1],f,l,area,h[-1]+l[1]-l[0]-area


def evaluate(v,t):
    # Contract the two 12-state prefix rows with the terminal column.
    z = 0
    for k,u in enumerate(v):
        i,j = 'AB' if k<12 else 'BA'
        m,f,d,l = k%12<6,k%6//2==0,k%6//2==1,k%2==0
        z += u*(m*d*t['h']+m*t['w'+j]-m*f*t['z'+i+j]+d*t['w'+i]+t['R']
                -f*t['S'+i+j]-m*d*l*t['v'+j]-m*l*t['r'+j+j]
                +m*f*l*t['q'+i+j]-d*l*t['r'+i+j]+f*l*(i=='A')*t['T'])
    return z


def other_pair():
    reverse = sum((1-((ROWS[i] >> j)&1)) << k for k,(i,j) in enumerate(
        (i,j) for i in range(8) for j in range(i+1,8)))
    hist = stats(8,reverse)
    return [ext(resp(hist,32,m)+resp(hist,m,32),0) for m in MASKS[::-1]]


def entrance(w):
    n = len(w)
    r = tuple((((1<<n)-(2<<i)) | ((1-(x>>1))<<n)) for i,x in enumerate(w))
    r += (sum((x>>1)<<i for i,x in enumerate(w)),)
    t = (r,1<<n,((2<<n)-1)^sum((x&1)<<i for i,x in enumerate(w)))
    return join(core((1,)),t)


def coefficients(u):
    x = (0,)+tuple(u)+(0,)
    return [2*x[i]-x[i-1]-x[i+1] for i in range(1,len(x)-1)]


def balance(w):
    v = (0,)+tuple(w)+(0,)
    u = tuple(x>>1 for x in v)
    s = diagonal(v)
    for i,k in enumerate(coefficients(u)+[0]):
        if abs(s)<=1:
            # Free input positions are 1,...,n in the padded string.
            z = tuple(x^(j<i) for j,x in enumerate(v))
            control = (int(s==1),2+int(s==-1),2,0)
            return z+control,i
        s += k*(1-2*(v[i]&1))
    raise AssertionError(w)


def ways(k,s):
    """Completions for nonnegative weights abs(k), weighted sum s."""
    a,b = k.count(1),k.count(2)
    return (1<<k.count(0))*sum(comb(b,j)*comb(a,s-2*j)
                                for j in range(b+1) if 0<=s-2*j<=a)


def code(u,index=None,v=None):
    # Rank or unrank by lexicographic order after XOR with u.
    k = coefficients(u)
    s = sum(max(0,t) for t in k)
    k = list(map(abs,k))
    if v is None and not 0<=index<ways(k,s):
        raise ValueError(index)
    rank = 0
    bits = []
    for j,t in enumerate(k):
        a = ways(k[j+1:],s)
        one = index>=rank+a if v is None else u[j]^v[j]
        if one:
            rank += a
            s -= t
        bits.append(int(one)^u[j])
    assert s==0
    return tuple(bits),rank


def main():
    p,q = prefix_vectors(),other_pair()
    def diff(p):
        return tuple((b-a)//2 for a,b in zip(*p))
    d = diff(p)
    # The raw states may differ in invisible directions. Equality of
    # the linear forms follows by testing the formal coordinate vectors.
    fields = list(sig(*core(())))
    for name in fields:
        e = {k:int(k==name) for k in fields}
        expect = int(name in ('zBA','vA','rBA'))-int(name in ('zAB','vB','rAB'))
        assert evaluate(d,e)==evaluate(diff(q),e)==expect
    ends = [[join(core((0,)),reverse_prefix(ROWS,a,b)) for a,b in masks]
            for masks in ([(m,32) for m in MASKS],[(32,m) for m in MASKS[::-1]])]
    for idx,blocks in enumerate(ends):
        for sign,y in enumerate(blocks):
            h,f,l,a,g = kernel(y)
            assert h==105 and f==(105,105) and g==(125,77)[idx]+8*sign
            assert g==evaluate(d,sig(*y))
    for row,y in zip(p,ends[1][::-1]):
        t = sig(*y)
        states = {tuple(z%3 for z in row)}
        work = list(states)
        while work:
            v = work.pop()
            assert evaluate(v,t)%3==0
            for i in range(4):
                y = tuple(a%3 for a in ext(v,i))
                if y not in states:
                    states.add(y)
                    work.append(y)
        print('Modulo three closure',len(states))
    tri = ((2,4,1),2,4)
    base = [[sig(*join(x,y)) for y in ends[1]] for x in (core(()),tri)]
    for n in range(4):
        for w in product(range(4),repeat=n):
            for flag,x in enumerate((core(w),join(core(w),tri))):
                h,_,_,_,g = kernel(x)
                assert g==evaluate(d,sig(*x))
                terms = base[flag]
                for letter in reversed(w):
                    terms = [guard(t,letter>>1,letter&1) for t in terms]
                vals = [evaluate(p[j],terms[1-j]) for j in (0,1)]
                assert vals[0]-vals[1]==96*h
    for n in range(5):
        for w in product(range(4),repeat=n):
            y = entrance((2,0,1,0)+w+(0,0))
            assert kernel(y)[-1]==1+diagonal(w)
            if n<=1:
                heights = [evaluate(v,sig(*y)) for v in p]
                assert heights[1]-heights[0]==2+2*diagonal(w)
                print(w,heights)
    for n in range(8):
        counts = {}
        for w in product(range(4),repeat=n):
            z,i = balance(w)
            assert not diagonal(z)
            assert tuple(x^(j<i) for j,x in enumerate(z[:n+2]))==(0,)+w+(0,)
            u = tuple(x>>1 for x in w)
            counts.setdefault(u,0)
            if diagonal(w):
                continue
            v = tuple(x&1 for x in w)
            index = code(u,v=v)[1]
            assert code(u,index)==(v,index)
            counts[u] += 1
        for u,value in counts.items():
            k = coefficients(u)
            assert value==ways(list(map(abs,k)),sum(max(0,t) for t in k))
        if n:
            assert min(counts.values())==comb(n-1,(n-1)//2)
        print('Width',n,'min/max completions',min(counts.values()),max(counts.values()))


if __name__ == '__main__':
    main()
