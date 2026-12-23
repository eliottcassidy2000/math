"""Three-tenths placement via two roots. Standalone exact finite checks."""
from fractions import Fraction
from math import gcd, isqrt


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def core(word):
    # Inside core: apex b first, then sites. Distinguished vertex a beats b.
    wins = 1
    rows = [0] * (len(word)+1)
    for i, x in enumerate(map(int, word), 1):
        wins |= (x >> 1) << i
        if x & 1:
            rows[0] |= 1 << i
        else:
            rows[i] |= 1
        for j in range(1, i):
            rows[j] |= 1 << i
    return rows, wins


PROFILES = ((9,41,2,23), (23,71,0,37), (29,91,0,49), (91,557,0,315))
BOARDS = (
    (core('1030'), core('1130')),
    (core('013322'), core('013222')),
    (([126,84,56,114,96,66,4],118), ([126,84,56,114,32,66,20],118),
     ([510,436,376,498,224,448,386,260,16],502)),
    (([254,156,248,48,224,66,138,40],126), ([254,148,248,114,224,194,130,8],126),
     ([1022,988,888,944,864,450,648,788,576,32],1006)),
)


def endpoints(rows):
    # Number of directed paths on each vertex subset by final vertex.
    orders = [[0]*len(rows) for _ in range(1 << len(rows))]
    for i in range(len(rows)):
        orders[1 << i][i] = 1
    for mask, vec in enumerate(orders):
        for i, w in enumerate(vec):
            todo = (rows[i] & ~mask) if w else 0
            while todo:
                bit = todo & -todo
                orders[mask | bit][bit.bit_length()-1] += w
                todo -= bit
    return orders


def measure(rows, wins):
    n = len(rows)
    full = (1 << n)-1
    check(0 <= wins <= full, wins)
    for i, row in enumerate(rows):
        check(0 <= row <= full and not (row >> i & 1), rows)
        for j in range(i):
            check((row >> j ^ rows[j] >> i) & 1, (rows,i,j))
    reach = full ^ wins
    for _ in rows:
        reach |= sum(1 << i for i, row in enumerate(rows) if row & reach)
    check(reach == full, 'strong after nonempty unpadded prefix')
    ends = endpoints(rows)
    starts = endpoints([full ^ r ^ (1 << i) for i, r in enumerate(rows)])[-1]
    alpha = sum(q for i,q in enumerate(starts) if wins >> i & 1)
    total = [sum(e) for e in ends]
    total[0] = 1
    t = sum(q*total[full ^ s] for s,vec in enumerate(ends)
            for i,q in enumerate(vec) if not wins >> i & 1)
    big = [r | ((1 << n) if not wins >> i & 1 else 0)
           for i,r in enumerate(rows)] + [wins]
    return total[-1], t, alpha, sum(endpoints(big)[-1])


def profiles():
    for i,(h,t,a,k) in enumerate(PROFILES):
        check(gcd(h,t) == 1 and h % 2 == 1, i)
        (lo,x),(hi,y),*seven = BOARDS[i]
        check(measure(lo,x) == (h,t,a,k), (i,0))
        check(measure(hi,y) == (h,t,a,k+2), (i,1))
        changed = sum(bin(u^v).count('1') for u,v in zip(lo,hi))
        check(x == y and changed == (6 if i == 3 else 2), i)
        if seven:
            check(measure(*seven[0]) == (7*h,7*t,7*a,7*k), (i,7))
    check(41**2*23 < 71**2*9 < 45**2*23 < 2*41**2*23 < 94**2*9, 'cover 1')
    check(91**2*728 < 557**2*29 < 120**2*728 < 2*91**2*728 < 648**2*29, 'cover 2')


def height(i,n):
    h,t,a,k = PROFILES[i]
    y = k+(h+t)*n-a*(n & 1)
    while n:
        z = n >> 1
        if n & 1:
            y -= h*(z+(z & 1))
        n = z
    return y


def rev(n,w):
    check(0 <= n < 1 << w, (n,w))
    return int(format(n, '0%db' % w)[::-1], 2) if w else 0


def R(n):
    return Fraction(rev(n, n.bit_length()), 1 << n.bit_length())


def floor_root(A, rhs, sign, scale):
    # Floor of scale times (A + sign*sqrt(A**2-rhs))/2.
    p,q = A.numerator*rhs.denominator, A.denominator*rhs.denominator
    D = p*p-rhs.numerator*(q//rhs.denominator)*q
    p = p*scale.numerator
    D *= scale.numerator**2
    r = isqrt(D)
    return (p+(r if sign > 0 else -r-(r*r != D)))//(2*q*scale.denominator)


def choose(X, group, z):
    choices = []
    for i in (group, group+1):
        h,t,_,_ = PROFILES[i]
        level = (X*h//(t*t)).bit_length()-1
        upper = 45 if i == 0 else t+h
        margin = min(X*h - (t*t << level), (upper*upper << level) - X*h)
        if margin > 0:
            choices.append((Fraction(margin,h),i,level))
    _,i,level = max(choices)
    h,t,_,_ = PROFILES[i]
    c = 1+level % 2
    m = 1 << ((level+1)//2)
    B = 1 << (6+(X.bit_length()+9)//10)
    goal = isqrt(4*c*h*X-1)+1
    j = (goal-t*m+h*B-1)//(h*B)+1
    if i == 0 and c == 1:
        while (23+50*(m*B*j-1)-2-z) % 3:
            j += 1
    A = B*j+Fraction(t*m,h)
    rhs = Fraction(4*c*X,h)
    check((A-4*B)**2 <= rhs <= (A-B)**2, 'sum')
    # Compute floor(2h times the distance to the nearest integer).
    scale = 2*h
    def distance(sgn):
        low = floor_root(A, rhs, sgn, Fraction(scale,B))
        high = -floor_root(-A, rhs, -sgn, Fraction(scale,B))
        return min(low % scale, -high % scale)
    sign = max((1,-1), key=distance)
    check(distance(sign) >= 1, 'two roots')
    I = floor_root(A, rhs, sign, Fraction(1,B))
    delta = Fraction(c,B)*(1-R(I)-R(j-1-I))-Fraction(c,m)
    T = A+delta
    u0 = floor_root(T,rhs,sign,Fraction(1,c))
    check(B <= 4*h*(c*u0-I*B) <= 4*h*B-B, 'corrected root')
    return i,c,m,B,j,sign,I,T,u0


def evaluate(X, params, U):
    i,c,m,B,j,sign,I,T,u0 = params
    h,t,_,_ = PROFILES[i]
    check(c*U//B == I, 'block')
    V = B*j-1-c*U
    check(0 <= V < m and U > 0, 'tails')
    n = m*U+m-1-rev(V,m.bit_length()-1)
    check(i != 0 or n % 2 == 1, 'first row parity')
    x = Fraction(n,m)
    y = Fraction(t*m,h)+V+1-R(U)
    check(c*x+y == T, 'exact sum')
    L = height(i,n)
    check(abs(L-h*x*y) < 4*h*(n.bit_length()+1), 'product')
    return n,L


def check_gaps(X, params):
    i,c,m,B,j,sign,I,T,u0 = params
    U = I*B//c
    for v in (U, U+B//(2*c)-1, u0, U+B//c-2):
        diff = sign*(evaluate(X,params,v)[1]-evaluate(X,params,v+1)[1])
        check(diff > 0 and diff**5 * 10**15 > X, 'spacing')
        check(diff**10 < 10**50 * X**3, 'upper spacing')


def place(X, params, tau, z, M, d):
    i,c,m,B,j,sign,I,T,u0 = params
    U = u0-sign*tau*(1 << (d+6))
    n,L = evaluate(X,params,U)
    if (L-z) % 4:
        U ^= 1
        n,L = evaluate(X,params,U)
    check((L-z) % 4 == 0, 'parity')
    w = m.bit_length()-1
    for k in range(1 << d):
        a = n ^ (k << (w+4)) ^ (rev(k,d) << (w-c-4-d+1))
        value = height(i,a)
        if (value-z) % (4*M):
            continue
        check(evaluate(X,params,U ^ (k << 4)) == (a,value), 'toggle')
        err = tau*(value-X)
        check(err > 2 and err**10 <= (10**6 << d)**10 * X**3, 'side')
        return k, err
    raise ArithmeticError(('no hit in finite search',i,c,M,d))


def main():
    profiles()
    print('four profiles, edits and both sevenfold profiles passed')
    for group in (0,2):
        seen = set()
        for q in range(256,1024):
            X = q << 240
            p = choose(X,group,23)
            i,c,_,_,_,sign,_,_,_ = p
            seen.add((i,c,sign))
            check_gaps(X,p)
            for tau in (-1,1):
                place(X,p,tau,23,1,0)
        check(len(seen) == 8, seen)
        print('768 targets, both sides, all profiles, dilations and signs', group)
        for q in ((256,379,445,758) if group == 0 else (256,287,462,574)):
            X = (q << 360)+23
            p = choose(X,group,23)
            M = (9,23,29,91)[p[0]]*17
            hits = [place(X,p,tau,23,M,16)[0] for tau in (-1,1)]
            print('exceptional conductor with 17', p[0], p[1], M, hits)
        for k,M in enumerate((3*7*17, 8*9*17, 13*61, 7*29, 23*17)):
            X = (1 << (356+23*k))+23
            p = choose(X,group,23)
            hits = [place(X,p,tau,23,M,16)[0] for tau in (-1,1)]
            print('residue', p[0], p[1], M, hits)


if __name__ == '__main__':
    main()
