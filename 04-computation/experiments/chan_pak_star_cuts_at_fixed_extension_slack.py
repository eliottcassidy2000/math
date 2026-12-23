"""Check one-triangle insertions by paths and independent cut registers."""
from itertools import combinations, product
from functools import lru_cache
from collections import Counter


def check(b):
    if not b:
        raise ArithmeticError("invalid attachment identity")


def trans(n):
    return tuple((1<<n)-(2<<i) for i in range(n))


def reverse(t):
    return tuple(((1<<len(t))-1) ^ x ^ (1<<i) for i,x in enumerate(t))


def boards(n):
    for mask in range(1<<(n*(n-1)//2)):
        out = [0]*n
        for k,(i,j) in enumerate(combinations(range(n),2)):
            if mask>>k&1:
                i,j = j,i
            out[i] |= 1<<j
        yield tuple(out)


def table(t):
    @lru_cache(None)
    def tail(i,w):
        if not w:
            return 1
        return sum(tail(j,w^(1<<j)) for j in range(len(t)) if w&t[i]&(1<<j))

    def h(w):
        return sum(tail(j,w^(1<<j)) for j in range(len(t)) if w&(1<<j)) if w else 1
    return h,tail


def register(t):
    # Root is zero.
    h,tail=table(t)
    m=(1<<len(t))-1
    u=table(reverse(t))[1](0,m-1)
    x=sum(h(i)*tail(0,m-1-i) for i in range(0,m,2))
    check(x-h(m)>=0 and x-h(m)+u>=h(m-1))
    return h(m),x,u


def glue(a,b):
    # Left in original orientation, right supplied as its converse.
    r,n = len(a),len(a)+len(b)
    t = [x|((1<<n)-(1<<r)) for x in a]+[x<<r for x in reverse(b)]
    t[0]^=1<<r
    t[r]^=1
    t.extend([((1<<n)-(1<<r))])
    for j in range(r):
        t[j] |= 1<<n
    h,_ = table(t)
    return h((1<<n)-1),h((2<<n)-1)


def test(a,b):
    p,x,u=register(a)
    q,y,v=register(b)
    h,g=glue(a,b)
    d=2*g-3*h
    check((h,g)==(p*q+x*y-u*v,p*q+2*x*y))
    check(d>= (x-p+u)*(y-q+v))
    if h>=23 and d<=5:
        if d==3:
            check(all(k==1 or k>2 and not (k-1)&(k-2) for k in (p,q)))
        else:
            check(d==5 and any((h+1)%c==0 and
                               not ((h+1)//c)&((h+1)//c-1) for c in (6,10)))
    return h,g,d


def root(word):
    return (sum((x=='1')<<(i+1) for i,x in enumerate(word)),)+tuple(
        (r<<1)+(x=='0') for r,x in zip(trans(len(word)),word))


def run():
    hist=Counter()
    for n in range(2,7):
        for r in range(1,n):
            for a,b in product(boards(r),boards(n-r)):
                hist[test(a,b)[2]]+=1
    print("all labeled flanks through six old vertices",sum(hist.values()),"slacks 1,3,5",
          [hist[s] for s in (1,3,5)])
    for i,j in product(range(4),repeat=2):
        a=(0,) if not i else root('1'+'0'*i)
        b=(0,) if not j else root('1'+'0'*j)
        p=(1+(1<<i) if i else 1)*(1+(1<<j) if j else 1)
        check(test(a,b)==(2*p-1,3*p,3))
    for w,c in [('11',6),('101',10)]:
        for m in range(1,7):
            a=root(w+'0'*m)
            h,g,d=test(a,(0,))
            check(d==5 and h==(c<<m)-1 and g==3*c*(1<<(m-1))+1)
    print("first H>=23 for slack five",test(root('1100'),(0,)))
    # Two return arcs invalidate the single-return formula.
    x=table((6,4,0))[0](7)
    y=table((6,12,8,1))[0](15)
    check(x==1 and y==5 and 2*y-3*x==7)


if __name__=='__main__':
    run()
