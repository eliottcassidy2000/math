"""Integer checks for research/torus-floor-defect-32.md. Python 3, stdlib only."""
from itertools import combinations, permutations
from math import gcd, isqrt


def require(ok):
    if not ok:
        raise ValueError("failed check")


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def defect(n):
    z = sum(gcd(i,n)-1 for i in range(1,n))
    roots = sum(i**3 % n == 0 for i in range(1,n))
    return 2*z - roots


def literal(n):
    f = sum(i**3//n for i in range(1,n))
    p = sum(i*j//n for i in range(1,n) for j in range(1,n))
    h = x = 0
    for y in range(1,(n-1)*(n-2)+1):
        while (x+1)**3 <= n*y:
            x += 1
        h += x
    return f,p,h


def floors():
    rows = []
    for n in range(3,152,2):
        f,p,h = literal(n)
        d = defect(n)
        require(d == 4*p-f-h)
        require((d==32) == (n==15))
        if not prime(n):
            require(3*d >= 2*n-6)
            if n <= 51:
                rows.append((n,d))
        else:
            require(4*h == (3*n-5)*(n-1)*(n-2))
    print("Odd composite (n, defect) through 51",rows)
    print("Literal floor totals",[(n,literal(n)) for n in (15,23)])
    for n in (15,51,771,16395):
        d = defect(n)
        p = (2*d+5)//3
        require(3*p == 2*d+5 and d & (d-1) == 0)
        print("n, defect, p, prime, square neighbor",n,d,p,prime(p),isqrt(p+2)**2==p+2)
    require(3*5*1093==16395 and prime(1093) and prime(87383))


def square_successors():
    for modulus in (256,127):
        x,y = 1,8
        vals = []
        for _ in range(128):
            vals.append(x)
            x,y = y,(4*y-x)%modulus
        require((x,y)==(1,8))
        if modulus==256:
            require([j for j,v in enumerate(vals) if not v]==[29])
        else:
            require(vals[29]==81 and pow(2,7,127)==1)
            require(not {81,46}.intersection(2**j for j in range(7)))
        print("Pell modulus, reset pair, entry at 29",modulus,(x,y),vals[29])
    allowed = []
    for m in range(1,8):
        zsq = (4**m+11)//3
        if isqrt(zsq)**2 == zsq:
            allowed.append(2**(2*m-1))
    require(allowed==[8,32,2048])
    hits = []
    for n in range(3,3076,2):
        d = defect(n)
        if d in allowed:
            hits.append((n,d))
    require(hits==[(15,32),(771,2048)])
    require(all(prime((2*d+5)//3) for n,d in hits))
    print("Pell defects, all odd inverse hits through 3075",allowed,hits)


def square_sum(n):
    neighbors = [[] for _ in range(n+1)]
    for a,b in combinations(range(1,n+1),2):
        if isqrt(a+b)**2==a+b:
            neighbors[a].append(b)
            neighbors[b].append(a)
    def visit(x,seen,left,start):
        if not left:
            return 1,int(start==1 and start in neighbors[x])
        paths = cycles = 0
        for y in neighbors[x]:
            if not (seen>>y & 1):
                p,c = visit(y,seen | 1<<y,left-1,start)
                paths += p
                cycles += c
        return paths,cycles
    totals = [visit(x,1<<x,n-1,x) for x in range(1,n+1)]
    return tuple(sum(col)//2 for col in zip(*totals))


def pair(T):
    n = len(T)
    size = 1<<n
    dp = [[0]*n for _ in range(size)]
    h = [0]*size
    h[0] = 1
    for i in range(n):
        dp[1<<i][i] = 1
    for mask in range(1,size):
        h[mask] = sum(dp[mask])
        for i,count in enumerate(dp[mask]):
            if not count:
                continue
            choices = T[i] & ~mask
            while choices:
                v = choices & -choices
                choices -= v
                dp[mask|v][v.bit_length()-1] += count
    return h[-1],sum(x*h[size-1-i] for i,x in enumerate(h))


def census():
    for n in range(1,7):
        arcs = list(combinations(range(n),2))
        found = set()
        for bits in range(1<<len(arcs)):
            T = [0]*n
            for k,(a,b) in enumerate(arcs):
                if bits>>k & 1:
                    a,b = b,a
                T[a] |= 1<<b
            h,q = pair(T)
            require(n==1 or q%4==0)
            require((q-(-1)**n*h)%3==0)
            require(1367 not in (6*q-h,6*q+h))
            found.add((h,q))
        print("Order, labelled tournaments, distinct pairs, (H,Q) at H=23 or 25",
              n,1<<len(arcs),len(found),sorted((h,q) for h,q in found if h in (23,25)))


def certificate(T):
    n = len(T)
    V = range(n)
    require(all(0 <= x < 1<<n and not (x>>i & 1) for i,x in enumerate(T)))
    require(all(((T[i]>>j)^(T[j]>>i)) & 1 for i,j in combinations(V,2)))
    for i in V:
        seen = 1<<i
        for _ in V:
            for j in V:
                if seen>>j & 1:
                    seen |= T[j]
        require(seen == (1<<n)-1)
    count = sum(all(T[i]>>j & 1 for i,j in zip(word,word[1:])) for word in permutations(V))
    require(count == pair(T)[0])
    return count


def flips():
    # Five-vertex bouquet with vertex 2 inflated to the arc 2 -> 5.
    small = [2+8,4+32+8+16,1+32,4+32+16,1+4+32,1]
    large = [246,176,162,327,396,472,150,8,199]
    for T,i,j,p in ((small,1,4,23),(large,1,3,1367)):
        a = certificate(T)
        T[i] ^= 1<<j
        T[j] ^= 1<<i
        b = certificate(T)
        require((a,b)==(p,p+2))
        print("Strong flip, endpoints, counts",i,j,a,b)


if __name__ == "__main__":
    floors()
    square_successors()
    for n,expected in ((15,(1,0)),(23,(3,0)),(32,(392,1))):
        c = square_sum(n)
        print("Square graph size, paths and cycles up to symmetry",n,c)
        require(c==expected)
    flips()
    census()
