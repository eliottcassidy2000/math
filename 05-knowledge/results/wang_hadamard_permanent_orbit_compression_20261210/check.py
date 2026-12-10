"""Exact checks for permanent orbit compression (standard Python only)."""
from random import Random


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def per(a):
    n = len(a)
    d = [0] * (1 << n)
    d[0] = 1
    for mask in range(1, 1 << n):
        row, t, ans = a[mask.bit_count()-1], mask, 0
        while t:
            b = t & -t
            ans += row[b.bit_length()-1] * d[mask ^ b]
            t ^= b
        d[mask] = ans
    return d[-1]


def field(q):
    if q != 27:
        return (lambda a,b:(a-b)%q), (lambda a,b:a*b%q)

    def sub(a,b):
        return sum(((a//3**i-b//3**i)%3)*3**i for i in range(3))

    def mul(a,b):
        # GF(3)[X]/(X^3-X-1); the modulus is rootless over GF(3).
        c = [0]*5
        for i in range(3):
            for j in range(3):
                c[i+j] += (a//3**i%3)*(b//3**j%3)
        for i in (4,3):
            c[i-2] += c[i]
            c[i-3] += c[i]
        return sum((c[i]%3)*3**i for i in range(3))

    return sub,mul


def paley(q, kind):
    sub,mul = field(q)
    squares = {mul(x,x) for x in range(1,q)}
    require(len(squares)==(q-1)//2, 'quadratic residues')
    c = [[0]*(q+1) for _ in range(q+1)]
    for x in range(q):
        c[0][x+1] = 1
        c[x+1][0] = -1 if kind == 1 else 1
        for y in range(q):
            if x != y:
                c[x+1][y+1] = 1 if sub(y,x) in squares else -1
    m = q+1
    if kind == 1:
        h = [[c[i][j]+(i==j) for j in range(m)] for i in range(m)]
        for row in h[1:]:
            row[0] = -row[0]
            # Normalize by multiplying the entire row by its former first sign.
            for j in range(1,m):
                row[j] = -row[j]
        return h
    return [[(c[i%m][j%m]+(i%m==j%m)) * (1 if i<m else -1)
              if (i<m)==(j<m) else c[i%m][j%m]-(i%m==j%m)
              for j in range(2*m)] for i in range(2*m)]


def check_h(h):
    require(all(all(abs(x)==1 for x in row) for row in h), 'sign values')
    require(all(sum(x*y for x,y in zip(h[i],h[j]))==len(h)*(i==j)
                for i in range(len(h)) for j in range(i+1)), 'orthogonality')


def controls():
    # C3 x C3: A and C are isomorphic orbits, B has a different kernel.
    # Equal size is insufficient. The last orbit is a singleton.
    orbits = [(0,1,2),(3,4,5),(6,7,8),(9,)]
    g = [1,2,0,3,4,5,7,8,6,9]
    h = [0,1,2,4,5,3,6,7,8,9]
    rng = Random(20261210)
    wrong = 0
    for _ in range(40):
        a = [[None]*10 for _ in range(10)]
        for i in range(10):
            for j in range(10):
                if a[i][j] is not None:
                    continue
                z = rng.randrange(-3,4)
                x,y=i,j
                for _ in range(3):
                    u,v=x,y
                    for _ in range(3):
                        a[u][v]=z
                        u,v=h[u],h[v]
                    x,y=g[x],g[y]
        w = [[sum(a[o[0]][j] for j in t) for t in orbits] for o in orbits]
        right = per([[w[i][j] for j in (0,2)] for i in (0,2)])*w[1][1]*w[3][3]
        require(per(w)%3==right%3,'triangular compression')
        require(all(w[i][j]%3==0 for i,j in ((0,1),(1,0),(1,2),(2,1),(3,0),(3,1),(3,2))), 'forbidden blocks vanish')
        wrong += (per([[a[o[0]][t[0]] for t in orbits] for o in orbits])%3 != right%3)
        require(per(a)%3==right%3,'compression by orbit type')
    require(wrong>0,'naive compression differs')
    print(f'C3^2 orbit-type controls: 40 pass; raw representatives fail {wrong} times')


def main():
    for q in (3,7,11,19,27):
        p = 3 if q==27 else q
        h = paley(q,1)
        check_h(h)
        require(sum(h[1][1:])==-1,'normalized core row sum')
        if q < 27:
            value=per(h)
            require(value % p == p-1,'permanent residue')
            print(f'Paley I q={q}: permanent={value}, mod {p}={value%p}')
        else:
            print('Paley I q=27: exact orthogonality/core sum checks; residue 2 by theorem')
    h=paley(5,2)
    check_h(h)
    require(per([[h[i][j] for j in (0,6)] for i in (0,6)])==0,'fixed block')
    value=per(h)
    require(value % 5==0 and value != 0,'type-II blind control')
    print(f'Paley II q=5: permanent={value}, mod 5={value%5}')
    controls()


if __name__=='__main__':
    main()
