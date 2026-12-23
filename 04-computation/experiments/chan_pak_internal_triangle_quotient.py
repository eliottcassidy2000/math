"""Test every position of a marked internal triangle against direct path DP."""
from functools import lru_cache
from itertools import product


def check(b):
    if not b:
        raise ArithmeticError("failed dyadic quotient test")


def g(w):
    h,p = 1,0
    for bit in w:
        if bit=='0':
            h += p+(p&1)
        p = 2*p+int(bit)
    return h


def dp(w,n_wins,t):
    m = len(w)
    n = m+4
    old = ((1<<m)-1)<<3
    rows = [2|old,4|old,1|old]
    rows.extend(((1<<(n-1))-(1<<(i+4)))+((x=='0')<<(n-1))
                for i,x in enumerate(w))
    a = (1<<n_wins)-1
    for j in range(n_wins,3):
        rows[j] |= 1<<(n-1)
    rows.append(a + sum((b=='1')<<(i+3) for i,b in enumerate(w)))

    # Add the transitive prefix with all forward arcs except its apex contacts.
    for i,flag in enumerate(t):
        rows.append(((1<<(n-1))-1) + ((flag=='0')<<(n-1)))
        if flag=='1':
            rows[n-1] |= 1<<(n+i)
        for j in range(i):
            rows[n+j] |= 1<<(n+i)
    n+=len(t)
    for i in range(n):
        for j in range(n):
            check(((rows[i]>>j)&1)+((rows[j]>>i)&1)==int(i!=j))

    @lru_cache(None)
    def tail(v,s):
        if not s:
            return 1
        return sum(tail(j,s^(1<<j)) for j in range(n) if s&rows[v]&(1<<j))
    return sum(tail(v,(1<<n)-1-(1<<v)) for v in range(n))



def main():
    interior = 0
    for n in range(4,11):
        for j in range(1,n-2):
            for x in product('01',repeat=n-4):
                t='1'+''.join(x[:j-1])
                w=''.join(x[j-1:])+'0'
                K=-4-3*int(t,2)+(t[-1]=='1')+2*(w[0]=='0')
                check(dp(w,2,t)==3*g(t+'10'+w)+K)
                interior += 1
    print("all internal placements through length ten", interior)


if __name__=='__main__':
    main()
