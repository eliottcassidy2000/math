"""Mixed Hamilton counts, exact dyadic quotient and block contraction."""
from itertools import product
from functools import lru_cache
from math import isqrt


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


def prefix(w):
    if w[:2]=='11':
        return 1, w[1:], 2
    return 2,w[2:], -2 if w[2]=='0' else -4


def dp(w,n_wins):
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

    @lru_cache(None)
    def tail(v,s):
        if not s:
            return 1
        return sum(tail(j,s^(1<<j)) for j in range(n) if s&rows[v]&(1<<j))
    return sum(tail(v,(1<<n)-1-(1<<v)) for v in range(n))


def folded(base,odd):
    # Every displayed pair of free sites lies in the two mirror halves.
    return '1110'+base+('0' if odd else '')+base[::-1]+'1000'


def comb(x,k):
    return format(x,'0%db'%k)


def center_test(k,phase,target,s):
    # Integer evaluation on two prescribed aspect ratios, below the asymptotic
    # guaranteed free width. X=3*target is the center to approximate.
    L = 1<<22
    c=1<<phase
    R=isqrt(4*c*target)
    T=(R//L+1)*L
    D=isqrt(T*T-4*c*target)
    u=(T-1+D)//(2*c)
    v=T-1-c*u
    left,right=comb(u,k),comb(v,k+phase)
    check(len(left)==k and len(right)==k+phase)
    baseline=left+''.join(str(1-int(x)) for x in right[::-1])
    def opts():
        for word,inner in product(range(1<<(2*s)),range(2)):
            lo=list(baseline)
            for r,b in enumerate(str(inner)+'0'*s+comb(word,2*s)+'10'):
                lo[k-1-r]=lo[k+phase+r]=b
            w=''.join(lo)
            wins,tail,corr=prefix(w)
            check('10' in tail)
            yield 3*g(w)+corr
    values = list(opts())
    check(len({v%(1<<s) for v in values})==1<<(s-1))
    for h in values:
        check(h%3!=0 and abs(h-3*target)**3 <= 256*target*(1<<(7*s)))
    return len(values)


def main():
    cases = 0
    for n in range(3,10):
        for x in product('01',repeat=n-2):
            w = '1'+''.join(x)+'0'
            wins,tail,k = prefix(w)
            check(dp(tail,wins)==3*g(w)+k)
            cases += 1
    print("all endpoint-guarded words through length nine", cases)
    for a in range(1,451):
        m=3*a+48
        for t in range(1,a+1):
            k,u=divmod(m+1,t+1)
            E=(k-1)*t+u
            check(E>=5*t if 2*t<a else E>=3*a+19-t)
    print("block inequalities through 450", True)
    for a in range(1,7):
        s=a+2
        p=(s+2)//2+1
        d=2*a+2
        for odd,phase in product(range(2),repeat=2):
            addr = '1'*(p-1)+str(phase)
            def value(x):
                return g(folded('10'+comb(x,d)+addr,odd))
            h0=value(0)
            check((h0^g(folded('10'+'0'*d+addr[:-1]+str(1-phase),odd)))&2)
            delta=[value(1<<i)-h0 for i in range(d)]
            check(all(x%4==0 for x in delta))
            for i in range(d):
                for j in range(i):
                    dd = value((1<<i)|(1<<j))-h0-delta[i]-delta[j]
                    check(dd%4==0 and (dd//4+(1<<max(0,i-j-2)))%(1<<a)==0)
            check(len({value(x)%(1<<s) for x in range(1<<d)})==1<<a)
    print("both parity centers and all folded residues through 2^8",True)
    print("integer center tests", sum(center_test(100,p,((7 if i else 5)**2)<<(194+p),5)
                                      for p,i in product(range(2),repeat=2)))


if __name__=='__main__':
    main()
