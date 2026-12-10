"""Exact arithmetic replay; Python 3, no dependencies."""
from itertools import combinations
from random import Random


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def rank(a, p):
    a = [[x % p for x in row] for row in a]
    r = 0
    for j in range(len(a[0])):
        s = next((s for s in range(r, len(a)) if a[s][j]), None)
        if s is None:
            continue
        a[r], a[s] = a[s], a[r]
        v = pow(a[r][j], -1, p)
        for h in range(r+1, len(a)):
            if a[h][j]:
                z = a[h][j] * v
                a[h] = [(x-z*y) % p for x,y in zip(a[h],a[r])]
        r += 1
    return r


def gf27_mul(a,b):
    # Coefficients are base-three digits; X^3-X-1 has no root in GF(3).
    c = [0]*5
    for i in range(3):
        for j in range(3):
            c[i+j] += (a//3**i % 3)*(b//3**j % 3)
    for i in (4,3):
        c[i-2] += c[i]
        c[i-3] += c[i]
    return sum((c[i] % 3)*3**i for i in range(3))


def tmat(q):
    mul = gf27_mul if q == 27 else lambda x,y:x*y%q
    if q == 27:
        sub = lambda y,x: sum(((y//3**i-x//3**i)%3)*3**i for i in range(3))
        require(all(mul(a,b)!=0 for a in range(1,q) for b in range(1,q)),
                "GF(27) multiplication")
    else:
        sub = lambda y,x:(y-x)%q
    sq = {mul(a,a) for a in range(1,q)}
    return [[0 if x==y else 1 if sub(y,x) in sq else -1 for y in range(q)]
            for x in range(q)]


def border(s):
    return [[0]+[1]*len(s)]+[[-1]+row for row in s]


def flip(s, f):
    t = [row[:] for row in s]
    for i,j in f:
        t[i][j] *= -1
        t[j][i] *= -1
    return t


def cycle(s, n):
    def dfs(a):
        if len(a)==n:
            return a if s[a[-1]][0]==1 else None
        for x in range(1,len(s)):
            if x not in a and s[a[-1]][x]==1:
                b = dfs(a+[x])
                if b is not None:
                    return b
        return None
    return dfs([0])


def det(a):
    """Exact Bareiss elimination."""
    a = [row[:] for row in a]
    prev, sign = 1, 1
    for k in range(len(a)-1):
        b = next((i for i in range(k,len(a)) if a[i][k]), None)
        if b is None:
            return 0
        if b != k:
            a[k],a[b] = a[b],a[k]
            sign = -sign
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                n = a[k][k]*a[i][j]-a[i][k]*a[k][j]
                quo, rem = divmod(n,prev)
                require(rem==0,"Bareiss exact division")
                a[i][j] = quo
            a[i][k] = 0
        prev = a[k][k]
    return sign*a[-1][-1]


def main():
    rng = Random(20261210)
    for q,p,f in [(3,3,1),(7,7,1),(11,11,1),(19,19,1),(23,23,1),
                  (27,3,3),(31,31,1)]:
        s = tmat(q)
        b = border(s)
        rho = ((p+1)//2)**f
        cap = (q+1)//2
        require(rank(b,p)==rho,"center rank")
        require(all(sum(x*y for x,y in zip(b[i],b[j]))==q*(i==j)
                    for i in range(q+1) for j in range(q+1)), "conference")
        samples = 0
        for size in range(2,cap+1):
            for z in range(20):
                u = rng.sample(range(q),size)
                e = [ij for ij in combinations(u,2) if rng.randrange(2)]
                t = flip(s,e)
                delta = [[t[i][j]-s[i][j] for j in u] for i in u]
                require(rank(border(t),p)==rho+rank(delta,p),"sparse additivity")
                if size%2==0:
                    m = list(zip(u[::2],u[1::2]))
                    require(rank(border(flip(s,m)),p)==rho+size,"matching")
                samples += 1
        examples = []
        for n in range(3,cap+1,2):
            c = cycle(s,n)
            require(c is not None,"cycle example")
            t = flip(s,list(zip(c,c[1:]+c[:1])))
            require(all(sum(row)==0 for row in t),"cycle preserves scores")
            require(rank(border(t),p)==rho+n-1,"cycle rank jump")
            # Converse invariant after an independent permutation.
            pi = rng.sample(range(q),q)
            require(rank(border([[-t[i][j] for j in pi] for i in pi]),p)
                    ==rho+n-1,"quotient invariance")
            examples.append((n,rank(border(t),p)))
        if q >= 7:
            for u in [(0,1,2,3),(0,1,2,4),(0,1,3,4)]:
                a,b_,c,d = u
                pf = s[a][b_]*s[c][d]-s[a][c]*s[b_][d]+s[a][d]*s[b_][c]
                top = q*q-4*q+4*s[a][b_]*s[c][d]*pf
                require(det(border(flip(s,[(a,b_),(c,d)])))
                        == q**(cap-4)*top**2, "two-flip determinant")
        print(f"q={q:2d} p={p:2d} rank={rho:2d} sparse_checks={samples:3d} cycles={examples}")
    s = tmat(11)
    pentagon = (0,1,2,3,6)  # Explicit independent witness in the note.
    e = list(zip(pentagon,pentagon[1:]+pentagon[:1]))
    require(all(s[i][j]==1 for i,j in e),"named directed pentagon")
    require(rank(border(flip(s,e)),11)==10,"named pentagon rank")
    # In the regular quotient, a <=4-edit difference is one 3- or 4-cycle;
    # both defect matrices have rank 2.
    for n in (3,4):
        c = cycle(s,n)
        t = flip(s,list(zip(c,c[1:]+c[:1])))
        require(rank(border(t),11)==8,"short regular edit control")
    print("PASS: sparse support, quotient invariance, explicit pentagon, and Pfaffian controls")


if __name__ == "__main__":
    main()
