"""Check the Walsh fiber square, the six groups of five, and all 39 marks."""
from collections import Counter
from itertools import product

from chan_pak_thirty_nine_dyadic_packing import chart, decode, seq, turnback
from eight_binary_tilings_and_chess_lattices import linear_rank


def check(ok):
    if not ok:
        raise ArithmeticError("failed paired-completion check")


def f(x):
    a,b,c,d,e = map(int, format(x, '05b'))
    return 4*(c^d)+2*e+(b^c^e)


def turn(x):
    return x ^ (16 if (x ^ (x>>1)) & 1 else 0)


def chain(d):
    return sum(((1<<i)-1) % 5**j == 0 for i in range(1,d+1) for j in range(1,5))


def board_mask(b,w):
    if not w:
        return 255 << (8*b)
    table = {2: "s0 s1 d1 s5 s9 d-1 s13 s14",
             4: "s2 s3 d-2 s4 s10 s12 s11 d-3",
             8: "d7 d6 d5 d4 d-4 d-5 d-6 d-7"}
    s = table[w].split()[b]
    return sum(1<<(8*i+j) for i,j in product(range(8),repeat=2)
               if (i+j if s[0]=='s' else i-j)==int(s[1:]))


def run():
    names = {(x,y) for x,y in product(range(32),repeat=2) if f(x)==f(y)}
    check({x for x in range(32) if not f(x)} == {0,16,14,30})
    check({(turn(x),turn(y)) for x,y in names}==names)
    for D in ({0},{0,16},{0,16,14,30}):
        q = {(x,y) for x,y in names if x^y in D}
        n = len(q)
        check(n==32*len(D))
        check((chain(n-1),chain(n))=={32:(8,9),64:(18,19),128:(38,39)}[n])
        print(n, chain(n-1), chain(n))
    width = {0:0,16:8,14:2,30:4}
    groups = {}
    for x,y in names:
        key = (f(x)^4,width[x^y])
        groups.setdefault(key,set()).add((x,y))
    check(len(groups)==32 and all(len(v)==4 for v in groups.values()))

    def action(k):
        b,w = k
        return b,{0:0,2:4,4:2,8:8}[w]

    for k,g in groups.items():
        check({(turn(x),turn(y)) for x,y in g}==groups[action(k)])
        check(len({x for x,y in g if turn(x)==x})==2)
        check({(turn(x),y^x^turn(x)) for x,y in g}==g)
        if k[1] in (0,8):
            check(all(y^x^turn(x)==turn(y) for x,y in g))
    five = [{(b,w) for b in [a,a+1] for w in (2,4)} | {(a,8)} for a in range(0,8,2)]
    left = groups.keys()-set.union(*five)
    for a in (0,4):
        five.append({(b,w) for b,w in left if a<=b<a+4 and (b,w)!=(a,0)})
    check(groups.keys()-set.union(*five)=={(0,0),(4,0)} and (0,0) in groups[4,0])
    for g in five:
        check(len(g)==5 and {action(k) for k in g}==g)
        check(sum(k!=action(k) for k in g)%4==0)
    masks = [board_mask(*k) for k in groups]
    masks += [sum(1<<(8*i+j) for i in range(8) for j in range(a,a+w//2))
              for w in (2,4,8) for a in range(0,8,w)]
    check(len(masks)==linear_rank(masks)==39)

    E = {seq('10234'):None}
    for i,(_,p,q) in enumerate(chart):
        E[seq(p)], E[seq(q)] = (i,0),(i,1)
    def layer(p,c):
        j,lab = decode(E[p],c)
        return 0 if j%2 or lab!=0 else 2 if j==8 else 1
    typ,fixed = Counter(), Counter()
    for p,c in product(E,[None,0,1]):
        t = layer(p,c)
        r,d = turnback(p),None if c is None else 1-c
        check(t==layer(r,d))
        typ[t] += 1
        if (r,d)==(p,c):
            fixed[t] += 1
    check(typ=={0:32,1:6,2:1} and fixed=={0:2,2:1})
    print("five-sets, line rank, path reversal transpositions",
          len(five),linear_rank(masks),[(typ[i]-fixed[i])//2 for i in range(3)])


if __name__ == '__main__':
    run()
