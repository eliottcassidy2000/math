"""Rule 30 cut moments, twin tournament and distance certificates."""
import hashlib
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
import sys


def check(x):
    if not x:
        raise ArithmeticError("certificate failed")


def sylvester(d):
    if d == 1:
        return [[0]]
    h = sylvester(d//2)
    return ([r + [x+int(i==j) for j,x in enumerate(r)]
             for i,r in enumerate(h)] +
            [[x-int(i==j) for j,x in enumerate(r)] + [-x for x in r]
             for i,r in enumerate(h)])


def lift(a):
    d = len(a)
    h = sylvester(d)
    def edge(i,j):
        x,y = i//(2*d), j//(2*d)
        r,c = i//2%d, j//2%d
        if x < y:
            return a[r][c]
        if x > y:
            return -a[c][r]
        if r == c:
            return int(i<j)-int(i>j)
        return h[r][c] * (-1)**((i+j)%2)
    return [[edge(i,j) for j in range(4*d)] for i in range(4*d)]


def gauge(t):
    side = [1]
    for i in range(1,len(t)):
        side.append(side[-1]*t[i-1][i])
    return [[side[i]*side[j]*x for j,x in enumerate(r)]
            for i,r in enumerate(t)]


def diamonds(t):
    count = 0
    for q in combinations(range(len(t)),4):
        degrees = sorted(sum(t[i][j]>0 for j in q) for i in q)
        count += degrees in ([0,2,2,2],[1,1,1,3])
    return count


def distance(t):
    # Best order of each subset by its last vertex.
    out = [sum((x>0)<<j for j,x in enumerate(r)) for r in t]
    f = [0]
    for mask in range(1, 1<<len(t)):
        f.append(min(f[mask^(1<<i)]+(out[i]&mask).bit_count()
                     for i in range(len(t)) if mask>>i&1))
    return f[-1]


def gram(a):
    return sum(sum(i*j for i,j in zip(x,y))**2 for x in a for y in a)


def statistics(d,g):
    n = 4*d
    trace = 32*d**3 + 4*d + 32*g
    count = (8*d**4 - 2*d**2)//3 - d**3 - g
    bound = (comb(n,2)-isqrt(isqrt(n**4*trace))+1)//2
    return trace, count, bound


def direct(a, do_distance=True):
    t = lift(a)
    s = gauge(t)
    n = len(t)
    check(all(s[i][i+1]==1 for i in range(n-1)))
    tr, count, bound = statistics(len(a),gram(a))
    check(tr == gram(t) == gram(s))
    check(count == diamonds(t) == diamonds(s))
    if do_distance:
        delta = distance(s)
        check(delta >= bound and tr <= 4*n*n*(comb(n,2)-2*delta))
        return delta


def main():
    data = Path(sys.argv[1]).read_bytes()
    check(hashlib.sha256(data).hexdigest() ==
          '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    for d in [1,2]:
        for vals in product((-1,1),repeat=d*d):
            direct([vals[d*i:d*(i+1)] for i in range(d)])
    for m in range(3,24):
        width = (m-1)//2
        rows, d = 1<<width, 1<<(m-1-width)
        bits = data[rows*d:2*rows*d]
        # Repeating each row to square multiplies the moment by (d/rows)^2.
        x = [int.from_bytes(bits[i::rows],'little') for i in range(rows)]
        g = (d//rows)**2 * (rows*d*d+2*sum(
            (d-2*(a^b).bit_count())**2 for j,a in enumerate(x) for b in x[:j]))
        tr, count, bound = statistics(d,g)
        exact = '-'
        if d <= 8:
            a = [[1-2*bits[i%rows+j*rows] for j in range(d)] for i in range(d)]
            check(gram(a)==g)
            exact = direct(a, d<=4)
        print(m,4*d,g,count,bound,exact)


if __name__ == '__main__':
    main()
