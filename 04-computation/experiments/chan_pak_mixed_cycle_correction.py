"""Exact controls for mixed-cycle correction and strong induced growth."""
from itertools import combinations
from fractions import Fraction
from functools import lru_cache


def check(ok):
    if not ok:
        raise ArithmeticError("mixed-cycle control failed")


def constants():
    check(6**50 > 2**13 * 5**50)
    check(5**97 * 3**297 > 5**297)
    check(5**4 * 2**15 >= 3**15)
    check(6**2 > 2**5)
    for m, c in [(6, Fraction(65,24)), (7,Fraction(78,11))]:
        check(Fraction(m-1,1)/(Fraction(50,13)-(m-4))==c)
        for r in range(m+1):
            rhs=15*r-7*(int(r>=2)+c*int(r>=5))
            check(rhs<=0 or 2**rhs.numerator <= (1+r)**(23*rhs.denominator))
    print("exact powers pass at both boundary row counts")


def words(n):
    for mask in range(1 << (n*(n-1)//2)):
        t = [0]*n
        for k,(i,j) in enumerate(combinations(range(n),2)):
            if mask>>k&1:
                i,j=j,i
            t[i]|=1<<j
        yield tuple(t)


def bits(x):
    while x:
        v=x&-x
        yield v.bit_length()-1
        x-=v


def strong(t,s):
    for i in bits(s):
        reached=1<<i
        previous=0
        while previous!=reached:
            previous=reached
            for j in bits(previous):
                reached|=t[j]&s
        if reached!=s:
            return False
    return True


def hamilton(t):
    @lru_cache(None)
    def tail(i,s):
        return sum(tail(j,s^(1<<j)) for j in bits(t[i]&s)) if s else 1

    @lru_cache(None)
    def h(s):
        return sum(tail(i,s^(1<<i)) for i in bits(s)) if s else 1
    return h


def exhaustive():
    checked=0
    pair_only=0
    for n in range(3,6):
        full=(1<<n)-1
        for t in words(n):
            if not strong(t,full):
                continue
            h=hamilton(t)
            for s in range(1,full+1):
                checked+=1
                r=n-s.bit_count()
                check(2**r*h(full)>=3**r*h(s))
                if r and not any(h(s|1<<i)>h(s) for i in bits(full^s)):
                    pair_only+=1
                    check(any(h(s|1<<i|1<<j)>=3*h(s)
                              for i,j in combinations(bits(full^s),2)))
            check(sum(h(s) for s in range(full+1))*3**n<=h(full)*5**n)
    # A singleton inside a directed triangle needs two vertices at once.
    check(pair_only>0)
    print("nonempty subsets, require paired first step", checked,pair_only)


def close():
    # A, F, an intermediate triangle removed, free singletons, G.
    # Keep one entry and one exit, involving arbitrary vertices in F,G.
    for r in (1,2,3,4):
        blocks = [range(3),range(3,6),range(6,9)]
        n=12+r
        blocks += [range(i,i+1) for i in range(9,9+r)]+[range(9+r,n)]
        for f in blocks[1]:
            for g in blocks[-1]:
                t = [0]*n
                for i,j in combinations(range(n),2):
                    if (any(i in a and j in a and j-i==2 for a in blocks)
                       or (i==2 and j==g)
                       or (i<3 and j in blocks[1] and (i,j)!=(0,f))):
                        i,j=j,i
                    t[i]|=1<<j
                # f receives the sole entry, G sends the sole exit.
                h=hamilton(tuple(t))
                s=((1<<n)-1)^448
                check(strong(t,s))
                check(h(s)>=2**(r-1)*h(56)*h(7<<(9+r)))
    print("36 marked examples with an interior deletion")


if __name__=='__main__':
    constants()
    exhaustive()
    close()
