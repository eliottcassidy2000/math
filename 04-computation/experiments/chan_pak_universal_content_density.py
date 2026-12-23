"""Independent arithmetic and finite probability controls for the content law."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from chan_pak_independent_questions import apex, covers, content, word_value, check


def primes(n):
    return [p for p in range(3,n+1,2) if all(p%j for j in range(2,isqrt(p)+1))]


def constants():
    base = F(1)
    for p in primes(47):
        base *= 1-F(1,p**((p-1)//2))
    # Include every odd integer >=49 in the tail estimate.
    loss = F(1,49**24)*F(49,48)
    low = 638130016177565655979723527403
    check(low < (base-loss)*10**30 and base*10**30 < low+1,'product')
    print('density starts 0.'+str(low))


def filters():
    ratios = [F(2),F(1,2),F(3,2),F(2,3)]
    for p in primes(101)[2:]:
        for r in [F(2),F(3,2)]:
            # Integer shift filter on the actual signed distance kernel.
            coef = [1]
            for s in ratios:
                if s==r:
                    continue
                a,b = s.numerator,s.denominator
                coef = [b*y-a*x for x,y in zip(coef+[0],[0]+coef)]
            def mod(v):
                x = F(v)
                return (x.numerator*pow(x.denominator,-1,p))%p
            def filt(f,t):
                return sum(c*mod(f(t+i)) for i,c in enumerate(coef))%p
            gain = filt(lambda i:r**i,0)
            check(gain!=0,(p,r))
            def kernel(t):
                if r==2:
                    return -2**(abs(t)-1)
                return -F(1,4)*(F(3,2)**(abs(t)-1)+F(1,2)**(abs(t)-1))
            for i in range(3,12):
                check(filt(kernel,-i-3)==0,(p,r,i))
                scale = -F(1,2) if r==2 else -F(1,6)
                check(filt(kernel,i)==mod(scale*gain*r**i),(p,r,i))
            a,b = r.numerator,r.denominator
            L = (p-1).bit_length()+3
            seen = set()
            for t in range(p):
                vals = [mod(t*r**i) for i in range(L)]
                xs = [x if 2*x<p else x-p for x in vals]
                carries = tuple(a*x-b*y for x,y in zip(xs,xs[1:]))
                check(all(c%p==0 and abs(c)<=2*p for c in carries),p)
                seen.add(carries)
            check(len(seen)==p,(p,r))
    print('two shift filters and unique carry lists through prime 101')


def counts():
    for n in range(2,17):
        good = 0
        trials = 0
        P = primes(n+1)
        for u in product(range(2),repeat=n-2):
            w = (1,)+u+(0,)
            blocked = [p for p in P if all(word_value(w,i,p)==0 for i in range(1,(p+1)//2))]
            if n<=8:
                G = content(covers(apex(w)))
                check(blocked==[p for p in P if G%p==0],(w,G))
            trials += 1
            good += not blocked
        print('chain bits, free of universal divisors, all',n,good,trials)


if __name__=='__main__':
    constants()
    filters()
    counts()
