"""The binary and local terms of a two-apex difference on a common word."""
from itertools import product
from chan_pak_terminal_guard_interpolation import actual, core, guard, join, sig
from chan_pak_eight_vertex_area import area, ROWS, MASKS

D = ([170,220,153,240,97,198,133,16], [166,220,184,209,97,202,133,16])


def reverse_prefix(rows,a,b):
    # Converse, then swap the apices, so the apex edge is forward.
    return tuple(255^r^(1<<i) for i,r in enumerate(rows)),b,a


def reverse_word(w):
    # Entries returned here are terminal-convention LOSS bits.
    return tuple(2*(c&1)+(c>>1) for c in reversed(w))


def difference(ends,g):
    p,q = [guard(sig(*d),g>>1,g&1) for d in ends]
    delta = {k:q[k]-p[k] for k in p}
    assert all(delta[k] == 0 for k in ('h','wA','wB','R','vA','vB'))
    return delta


def formula(delta,w):
    """w is a nonempty word in win bits, no guard. Sum the one-active-slot terms."""
    d = delta
    value = d['T']
    x = {'A':[0]+[c>>1 for c in w],'B':[0]+[c&1 for c in w]}
    n = len(w)
    for i,j in ('AB','BA'):
        r,t,z = d['r'+j+j],d['r'+i+j],d['z'+j+i]
        # Only slot zero used. Its last letter is w[-1].
        value -= d['S'+i+j]
        value += (1-x[i][-1])*(d['q'+i+j]-d['z'+i+j]-r)
        c = -(r+t+z+d['S'+j+i])
        for l in range(1,n+1):
            if x[i][l]:
                value += c*(1 << (n-l))
                value += r*x[i][l-1]+z*x[j][l-1]+t*x[j][l]
                for k in range(l+1,n+1):
                    value += (1 << (k-l-1))*(r*x[i][k]+(z+t)*x[j][k])
    return value


def propagate(d,w):
    for t in w[::-1]:
        d = guard(d,1-(t>>1),1-(t&1))
    return d['T']+sum(d['q'+ij]-d['S'+ij]-d['z'+ij]-d['r'+ij[1]*2]
                      for ij in ('AB','BA'))+2*d['R']


def diagonal(w):
    x = [(0,0)]+[divmod(t,2) for t in w]+[(0,0)]
    return sum((u-y)*(v-z) for (u,v),(y,z) in zip(x,x[1:]))


def gray(trits):
    w = []
    x = 0
    for t in trits:
        x ^= t
        w.append(x)
    return tuple(w)+(int(x == 3),)


def main():
    area_pair = [reverse_prefix(ROWS,m,32) for m in MASKS]
    diag_pair = [reverse_prefix(r,128,18) for r in D]
    da,dd = difference(area_pair,0),difference(diag_pair,0)
    for d in da,dd:
        print({k:v for k,v in d.items() if v})
    for r in D:
        assert all(((r[i]>>j)^(r[j]>>i))&1 for i in range(8) for j in range(i))
    counts = []
    for n in range(7):
        successes = 0
        for w in product(range(4),repeat=n):
            v = tuple(3-x for x in reverse_word(w+(0,0)))
            assert formula(da,v) == 2-2*area(w)
            assert formula(dd,v) == 2+2*diagonal(w)
            successes += diagonal(w) == 0
            if n <= 3:
                assert formula(dd,v) == propagate(dd,v)
        counts.append(successes)
    print('Diagonal successes',counts)
    for n in range(8):
        assert all(diagonal(gray(t)) == 0 for t in product(range(3),repeat=n))
    for w in ((),(3,), (1,2), (2,3,1)):
        prefix = core(reverse_word((0,)+w+(0,0)))
        h = [actual(prefix,d) for d in diag_pair]
        assert h[1]-h[0] == 2+2*diagonal(w)
        print(w,h)
    # Test the binary terms when long-range coefficients do not cancel.
    triangles = [((2,4,1),*core(t)[1:]) for t in ((0,1,2),(0,2,1))]
    for g in range(4):
        d = difference(triangles,g)
        for n in range(1,5):
            for w in product(range(4),repeat=n):
                prefix = core(tuple(3-i for i in w)+(g,))
                x,y = [actual(prefix,r) for r in triangles]
                assert formula(d,w) == y-x


if __name__ == "__main__":
    main()
