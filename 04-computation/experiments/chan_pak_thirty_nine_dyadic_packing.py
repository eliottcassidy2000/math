"""An explicit path / colored packing / sign-orbit chart for 39."""
from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt

from square_sum_fifteen_eight_nine_torsion import matrix
from walsh_five_tree_completions_and_the_ninth_step import adj, add, scale


def check(ok):
    if not ok:
        raise ArithmeticError("invalid packing chart")


E = (12, 21, 24, 18, 1)
C = (2, 4, 1)
order = (8, 1, 15, 10, 6, 3, 13, 12, 4, 5, 11, 14, 2, 7, 9)
chart = (('024', '14023', '31240'), ('123', '02314', '40231'),
         ('031', '03124', '31024'), ('034', '12403', '12340'),
         ('02314', '23140', '31402'), ('03124', '24031', '40312'))


def directed(w, p):
    return all(w[i] >> j & 1 for i,j in zip(p, p[1:]))


def paths(w):
    return {p for p in permutations(range(len(w))) if directed(w, p)}


def seq(x):
    return tuple(map(int, x))


def turnback(p):
    return tuple((3,4,2,0,1)[i] for i in p[::-1])


def opposed(c):
    d = turnback(c)
    return min(d[i:]+d[:i] for i in range(len(d)))


def covers(p,c):
    return any((c+c)[i:i+len(c)] == p[j:j+len(c)]
               for i in range(len(c)) for j in range(6-len(c)))


def valuation(j):
    return (j & -j).bit_length()-1


def decode(seed, tri):
    # seed = absent or (cycle number, color), tri = absent or color
    if seed is None or tri is None:
        if seed is None:
            v, k = (3, 0) if tri is None else (2, tri)
        else:
            i, t = seed
            v, k = (0, 2*i+t) if i < 4 else (1, 2*(i-4)+t)
        label = 0
    else:
        i,t = seed
        v = 1+i//2
        k, r = divmod((i%2)*4+2*t+tri, 1<<v)
        label = (r//2+1, r%2)
    j = [a for a in order if valuation(a)==v][k]
    return j, label


def run():
    p5 = paths(E)
    p3 = paths(C)
    anti = [a for a in permutations(range(5))
            if all((E[i]>>j & 1) == (E[a[j]]>>a[i] & 1)
                   for i,j in combinations(range(5),2))]
    check(anti == [(3,4,2,0,1)])
    check(min(sum((E[p[i]]>>p[j]&1)<<k for k,(i,j) in enumerate(combinations(range(5),2)))
              for p in permutations(range(5))) == 41)
    cycles = {p for n in (3,5) for p in permutations(range(5),n)
              if p[0]==min(p) and directed(E,p+p[:1])}
    check(cycles == {seq(row[0]) for row in chart})
    a = {seq('10234'): None}
    for i,(c,p,q) in enumerate(chart):
        for t,word in enumerate((p,q)):
            check(covers(seq(word),seq(c)))
            a[seq(word)] = (i,t)
    b = {seq('201'):None, seq('012'):0, seq('120'):1}
    check(set(a)==p5 and set(b)==p3)
    check(sum(opposed(seq(chart[i][0]))==seq(chart[a[turnback(p)][0]][0])
              for p,(i,_) in list(a.items())[1:])==10)
    check({p for p in p5 if turnback(p)==p} == set(map(seq, ['10234','40231','31240'])))
    check(all(sum(turnback(p)==p and covers(p,c) for p in p5)==1 for c in cycles if len(c)==5))
    full = tuple(m | 224 for m in E)+tuple(m<<5 for m in C)
    check(paths(full)=={p+tuple(i+5 for i in q) for p,q in product(p5,p3)})
    check(all(isqrt(i+j)**2==i+j for i,j in zip(order,order[1:])))
    check(set(order)==set(range(1,16)))
    labels = {(p,q):decode(a[p],b[q]) for p,q in product(p5,p3)}
    check(len(set(labels.values()))==39)
    _,m = matrix()
    u = [tuple(t//64%8 for t in row) for row in adj(m)]
    tau, star = scale(2,u[3]), u[1]
    for j in range(1,16):
        v = valuation(j)
        labels_j = {x for i,x in labels.values() if i==j}
        orig = {(x,y) for x,y in product(range(16),repeat=2) if 2*x%16==j*y%16==0}
        sub = {add(scale(x//8,tau),scale(y//2,star)) for x,y in orig}
        units = {tau if k==0 else add(scale(k[0]<<(3-v),star),scale(k[1],tau))
                 for k in labels_j}
        check(len(orig)==len(sub) and len(units)==len(labels_j))
        check({min(x,scale(-1,x)) for x in sub if any(x)} ==
              {min(x,scale(-1,x)) for x in units})
    print("path counts and sign slots", len(p5),len(p3),Counter(x for x,_ in labels.values()))
    # Reflection of C is i -> -i mod 3. It fixes path 201.
    rev = {(p,q):(turnback(p),tuple((-i)%3 for i in q[::-1])) for p,q in labels}
    def level(x):
        return valuation(labels[x][0])
    check(all(rev[y]==x and level(x)==level(y) for x,y in rev.items()))
    fixed = Counter(level(x) for x,y in rev.items() if x==y)
    pairs = [sorted((x,y) for x,y in rev.items() if x<y and level(x)==i) for i in range(4)]
    check(fixed=={0:2,3:1} and list(map(len,pairs))==[3,6,5,4])
    batches = [[pairs[0].pop(),pairs[2].pop()]]+pairs
    root = {x:x for x,y in rev.items() if x==y}
    for group in batches:
        for (a,b),(c,d) in zip(group[::2],group[1::2]):
            root.update({a:c,c:b,b:d,d:a})
    check(all(root[root[x]]==rev[x] for x in rev))
    check(sum(level(x)!=level(y) for x,y in root.items())==4)
    w = seq('101000')
    apex = (sum(z<<i for i,z in enumerate(w,1)),)+tuple(
        (1-z)+sum(1<<j for j in range(i+1,7)) for i,z in enumerate(w,1))
    check(len(paths(apex))==39)
    print("fixed and paired by level", fixed, [3,6,5,4], "crossing paths", 4)


if __name__ == '__main__':
    run()
