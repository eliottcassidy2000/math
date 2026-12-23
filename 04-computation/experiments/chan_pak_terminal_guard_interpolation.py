"""Terminal signatures, guard reduction and the first cubic witnesses."""
from itertools import product
from chan_pak_splice_direct_dp import paths
from chan_pak_two_apex_terminal_responses import rank
from functools import lru_cache


def mul(x,y):
    r = []
    for s in range(len(x)):
        t = s
        a = x[0]*y[s]
        while t:
            a += x[t]*y[s^t]
            t = (t-1)&s
        r.append(a)
    return r


def dot(x,y):
    return sum(a*b for a,b in zip(x,reversed(y)))


@lru_cache(maxsize=40)
def endpoints(rows):
    N = 1 << len(rows)
    tab = [{} for _ in range(N)]
    for i in range(len(rows)):
        tab[1<<i][i,i] = 1
    for s in range(1,N):
        for (i,j),v in tab[s].items():
            m = rows[j] & ~s
            while m:
                t = m & -m
                xy = i,t.bit_length()-1
                d = tab[s|t]
                d[xy] = d.get(xy,0)+v
                m ^= t
    return tab


def sig(rows,A,B):
    tab = endpoints(tuple(rows))
    Q = len(tab)
    U = [sum(d.values()) for d in tab]
    U[0] = 1
    masks = [A,B]
    v,w,z = ([[0]*Q for _ in range(2)] for _ in range(3))
    z[0][0] = -1
    for s,items in enumerate(tab):
        for (i,j),num in items.items():
            for r in (0,1):
                l = masks[r]>>i&1
                v[r][s] += num*l
                w[r][s] += num*(masks[r]>>j&1)
                z[r][s] += num*l*(masks[1-r]>>j&1)
    ww = mul(*w)
    t = 0
    out = dict(h=U[-1],R=dot(ww,U))
    for r,X in enumerate('AB'):
        Y = 'BA'[r]
        j = 1-r
        out['v'+X] = v[r][-1]
        out['w'+X] = dot(w[r],U)
        out['r'+X+X] = dot(w[r],v[r])
        out['r'+X+Y] = dot(w[r],v[j])
        out['z'+X+Y] = dot(z[r],U)
        out['q'+X+Y] = dot(z[r],v[j])
        wz = mul(w[r],z[r])
        out['S'+X+Y] = dot(wz,U)+dot(ww,v[r])
        t += dot(wz,v[j])
    out['T'] = t
    return out


def guard(data,a,b):
    h,wA,wB = data['h'],data['wA'],data['wB']
    result = dict(h=h,R=3*data['R']+a*wB+b*wA)
    for X,Y,i,j in [('A','B',a,b),('B','A',b,a)]:
        result['v'+X] = i*h
        result['w'+X] = 2*data['w'+X] + i*h
        for Z in (X,Y):
            result['r'+X+Z] = data['r'+X+Z]+i*data['v'+Z]+(i if Z == X else j)*data['w'+X]
        result['z'+X+Y] = data['z'+X+Y] + i*data['w'+Y]+i*j*h
        result['q'+X+Y] = j*data['z'+X+Y] + i*data['r'+Y+Y]+i*j*data['v'+Y]
        result['S'+X+Y] = (2*data['S'+X+Y] + i*data['z'+X+Y] + 2*i*data['R']
                          + i*j*data['w'+X] + i*data['r'+Y+X] + j*data['r'+X+X])
    result['T'] = (data['T']+a*data['qAB']+b*data['qBA']+a*b*(data['rAB']+data['rBA'])
                   + b*data['SAB'] + a*data['SBA'])
    return result


def core(word):
    """Loss letters 2a+b, first site at bit zero."""
    n = len(word)
    return tuple((1<<n)-(2<<i) for i in range(n)),sum((x>>1)<<j for j,x in enumerate(word)),sum((x&1)<<j for j,x in enumerate(word))


def join(left,right):
    p,A,B = left
    q,C,D = right
    n = len(p)
    k = ((1<<len(q))-1) << n
    return tuple(x|k for x in p)+tuple(y<<n for y in q), A|(C<<n), B|(D<<n)


def actual(left,right):
    rows,A,B = join(left,right)
    n = len(rows)
    all_bits = (1<<n)-1
    out = [r | ((A>>i & 1)<<n) | ((B>>i & 1)<<(n+1)) for i,r in enumerate(rows)]
    return paths(out+[(all_bits^A) | (2<<n), all_bits^B])


def sparse_guard(n,i,j):
    # n chain vertices and a vertex winning only at site one.
    rows = [(1<<n)-(2<<k) + ((k>0)<<n) for k in range(n)]
    return rows+[1], 2*i, 2*j


def main():
    dat = [sig(*core(u)) for u in product(range(4),repeat=3)]
    def rows(data):
        return [list(a.values()) for a in data]
    assert rank(rows(dat)) == 17
    for a,b in product(range(2), repeat=2):
        assert rank(rows([guard(v,a,b) for v in dat])) == 13
    print("Ranks 17,13,13,13,13")
    for n in range(5):
        for w in product(range(4),repeat=n):
            D = core(w)
            d = sig(*D)
            for j in range(4):
                assert guard(d,j>>1,j&1) == sig(*core((j,)+w))
    print("Single-guard formulas through length four")
    D = (104,81,35,70,13,26,52)
    u,v = (D,92,92),(D,113,113)
    d,e = sig(*u),sig(*v)
    assert {k:e[k]-d[k] for k in d if e[k]!=d[k]} == dict(qAB=6,qBA=6)
    assert all(x%3==0 for x in d.values())
    print("Seven-terminal readings",d)
    for n in range(2,5):
        for i,j in ((0,1),(1,0),(1,(1<<(n-1))-1)):
            G = sparse_guard(n,i,j)
            assert paths(G[0]) == (1<<(n-1))+1
            first, last = actual(G,u), actual(G,v)
            assert first%3 == 0 and last-first == 6*(i+j)
            x,y = sig(*join(G,u)),sig(*join(G,v))
            assert {k:y[k]-x[k] for k in x if x[k]!=y[k]} == dict(T=6*(i+j))
    print('Guard programming at orders three, four, five')


if __name__ == '__main__':
    main()
