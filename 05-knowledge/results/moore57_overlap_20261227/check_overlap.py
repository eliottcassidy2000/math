from itertools import combinations, product


def graph(d):
    g = [set() for _ in range(d*d+1)]
    def edge(i,j):
        g[i].add(j)
        g[j].add(i)
    if d == 3:
        for i in range(5):
            edge(i,(i+1)%5)
            edge(i,i+5)
            edge(i+5,(i+2)%5+5)
    if d == 7:
        for i,j in product(range(5),repeat=2):
            edge(5*i+j,5*i+(j+1)%5)
            edge(25+5*i+j,25+5*i+(j+2)%5)
            for k in range(5):
                edge(5*i+j,25+5*k+(j+i*k)%5)
    return g


def bit(f):
    return sum(f[i]>f[j] for i,j in combinations(sorted(f),2))%2


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def test(d):
    g = graph(d)
    n = len(g)
    edges = [(i,j) for i,j in combinations(range(n),2) if j in g[i]]
    wedges = [(i,j) for i,j in combinations(range(n),2) if j not in g[i]]
    o, routes = {}, {}
    s = [[0]*n for _ in g]
    for i,j in wedges:
        k, = g[i] & g[j]
        o[i,j] = o[j,i] = k
    for i,j in wedges:
        k = o[i,j]
        f = {a:o[a,j] if a != k else k for a in g[i]}
        assert set(f.values()) == g[j]
        routes[i,j] = f
        routes[j,i] = {v:u for u,v in f.items()}
        s[i][j] = s[j][i] = bit(f)

    def D(i,j):
        return sum(s[j][k] for k in g[i])%2
    T = [r[:] for r in s]
    for i,j in edges:
        T[i][j] = T[j][i] = D(i,j) ^ D(j,i)
    def L(i,j):
        return (T[i][j]+sum(T[k][j] for k in g[i])+sum(T[i][k] for k in g[j]))%2
    print('degree',d,'rowpar',set(sum(r)%2 for r in T))
    print('Ledges',set(L(i,j) for i,j in edges),'Lwedges',set(L(i,j) for i,j in wedges))
    pen = set()
    for i,j in wedges:
        k = o[i,j]
        B = s[i][j] ^ D(k,i) ^ D(k,j)
        total = 0
        for x,y in routes[i,j].items():
            if x == k:
                continue
            C = (k,i,x,y,j)
            pen.add(tuple(sorted(C)))
            sig = (1+sum(s[C[h]][C[h-2]] for h in range(5)))%2
            f = {t:t for t in g[k]}
            for h in (0,2,4,1,3):
                a,b = C[h], C[(h+2)%5]
                f = {t:routes[a,b][v] for t,v in f.items()}
            assert f[i] == j and f[j] == i and bit(f) == (sig ^ 1)
            total ^= sig
        assert B == total ^ ((d-1)*(d-2)//2 % 2)
    index = {e:i for i,e in enumerate(edges)}
    ix = {e:i for i,e in enumerate(wedges)}
    rows = [0]*len(wedges)
    h = []
    for C in pen:
        es = sum(1 << index[pair] for pair in combinations(C,2) if pair in index)
        ws = [ix[pair] for pair in combinations(C,2) if pair in ix]
        h.append(sum(1 << k for k in ws))
        for k in ws:
            rows[k] ^= es
    print('cycle dimension',len(edges)-n+1,'K rank',rank(rows),'H rank',rank(h),
          'total wedges',len(wedges))
    print('rank T',rank(sum(v << j for j,v in enumerate(row)) for row in T))


if __name__ == '__main__':
    test(3)
    test(7)


def bounds():
    for h in range(1,72):
        q = 3250-h
        a = 3135-h
        lam = 225+3024*q
        assert (q-226)*lam > 3024*(a-2)**2
        assert (q-225)*lam > 3024*(a-1)**2
        assert q*lam-3250*a*a-2*a*115*h == 4*h*h+225*h
        assert 4*h*(h-1) < 8*(a+1)
        assert 2*a+111*h > 115*h+2
        if h >= 58:
            assert (2*(114-h)-h)**2 > 4*(1+4*(h-58))
    for f in range(4,17,4):
        v = (46-f)//2
        assert f*v*(v-1) > 71*13
    print("Rectangular recovery constants verified for h=1..71")


def recover(d):
    """Remove arbitrary sets, compute F from A and B, test the recovery identities."""
    from random import Random
    rng = Random(57)
    g = graph(d)
    cases = 0
    for h in range(1,2*d+1):
        for _ in range(15):
            missing = set(rng.sample(range(len(g)),h))
            visible = set(range(len(g))) - missing
            B = {x:g[x]&missing for x in visible}
            F = {x:missing-B[x]-set().union(*(B[j] for j in g[x]&visible)) for x in visible}
            for x in visible:
                predicted = set().union(*(g[j]&missing for j in B[x]))
                assert predicted == F[x]
                assert len(F[x]) == sum(len(g[i]&missing) for i in B[x])
                for y in visible:
                    assert len(B[x]&F[y]) == len(B[y]&F[x])
            assert sum(len(v)*(len(v)-1) for v in B.values()) + sum(
                len(g[i]&missing)**2 for i in missing) == h*(h-1)
            cases += 1
    print("degree",d,"deletion cases",cases)


if __name__ == '__main__':
    bounds()
    recover(3)
    recover(7)
