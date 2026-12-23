"""Exact dyadic phase intervals for mixed chains. No floating point decisions."""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from bisect import bisect_right

N=106
R=100
bands=[(Q(5,16),Q(15,32),-4),(Q(55,128),Q(33,64),2),
       (Q(513,1024),Q(35,64),8),(Q(33,64),Q(3,4),2)]


def check(z):
    if not z:
        raise ArithmeticError("chain capacity certificate failed")


def dy(x):
    # Representative in [1,2) modulo arbitrary powers of two.
    x=Q(x)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    x=x/Q(2)**k
    return x if x>=1 else 2*x


def params(r):
    if r:
        for j in range(2-r%2):
            yield 96*r+11-j,160*r+19-j-r%2
    yield 96*r+74,160*r+115


def multiplicity(x):
    b={k for a,c,k in bands for f in (2,4) if a*f<x<c*f}
    return 2*len(b)


def cells():
    endpoints={Q(1),Q(2)}
    for i in range(N):
        endpoints.update(dy(x/3**i) for a,b,_ in bands for x in (a,b))
    cuts=sorted(endpoints)
    bank=[]
    for a,b in zip(cuts,cuts[1:]):
        x=(a+b)/2
        v=[1]
        for _ in range(N):
            m=multiplicity(x)
            check(m in (2,4))
            v.append(m*v[-1])
            x=dy(3*x)
        bank.append(v)
    print("open phase cells",len(bank))
    return cuts,bank


def coefficients():
    cuts,bank=cells()
    beta=list(map(max,zip(*bank)))
    check(beta[N]==2**162)
    tau=Q(beta[N],3**N)
    check(tau<Q(2,125))
    u=sum(Q(z,3**j) for j,z in enumerate(beta[:N]))
    check(u<62 and u/(1-tau)<63 and u*tau/(1-tau)<1)
    print("106-step maximum numerator exponent",beta[-1].bit_length()-1)
    print("first block sum and infinite tail, upper millionths",
          -(-u*10**6//1),-(-u*tau/(1-tau)*10**6//1))
    events=defaultdict(int)
    for r in range(R+1):
        for a,b in params(r):
            lo=dy(9*a*b)
            hi=lo*Q((a+1)*(b+1),a*b)
            # Cover the closed interval by open cells meeting it in
            # positive length. Endpoints alone have zero limiting mass.
            idx=[i for i,(x,y) in enumerate(zip(cuts,cuts[1:]))
                 if any(x<hi/f and y>lo/f for f in (1,2))]
            check(idx)
            best=[max(bank[i][j] for i in idx) for j in range(N)]
            for j,num in enumerate(best):
                h=9*a*b*3**j
                events[dy(h)]+=Q(num,1<<h.bit_length())
    total=sum(events.values())
    # For each phase d, best/2^(floor(log2 h)+1) is present before
    # its jump and twice that after its jump.
    current=total
    sup=current
    arg=Q(1)
    for x,z in sorted(events.items()):
        current+=z
        if current/x>sup:
            sup=current/x
            arg=x
    check(current==2*total)
    print("cutoff jumps, maximizing phase",len(events),arg)
    val=4*186*sup
    tail=Q(4*186,9)*(Q(285,10**6)+Q(3*63,96*160*R))
    print("main, tail, total, septuple upper millionths",
          *[-(-y*10**6//1) for y in (val,tail,val+tail,(val+tail)*Q(7,6))])
    check(val<Q(46,100) and val+tail<Q(494,1000))
    check((val+tail)*Q(7,6)<Q(577,1000))


# Prefix cost dynamics for *distinct* composed integer corrections.


def menu(limit):
    # z=1,2 denotes a 01 or 10 slot. Last bit 1-j follows the slot.
    options=[]
    for p in range(limit+1):
        for z in (1,2):
            for j in (0,1):
                a=8*p+2*z+1-j
                d=3*p+2-p%2-2*j if z==1 else -3*p-4+p%2+2*j
                options.append((a,d))
    return sorted((a,b,d) for a,d in options for b,e in options
                  if d%3==2 and e==d+2)


def normalized(h):
    k=h.bit_length()
    return Q(h,2**k),Q(h+1,2**k)


def profile(row):
    a,b,d=row
    x,y=normalized(a)
    u,v=normalized(b)
    return x*u,y*v,d


@lru_cache(None)
def split(S,D):
    return tuple(tuple(sorted({(a+d)//3 for a in S for d in D if (a+d)%3==i}))
                 for i in range(3))


def costbank(kinds,n,paired=False):
    # Compare the recurrence with literal enumeration at small depths.
    ab=[profile(row) for row in kinds]
    base=sorted({Q(1),Q(2)}|{dy(t) for a,b,_ in ab for t in (a,b)})
    digits=[]
    for a,b in zip(base,base[1:]):
        x=(a+b)/2
        digits.append(tuple(sorted({d//2+j for l,h,d in ab for j in (0,1)
                                    for f in (2,4) if l*f<x<h*f})))
    cuts=sorted({Q(1),Q(2)}|{dy(t/3**j) for j in range(n)
                               for a,b,_ in ab for t in (a,b)})
    @lru_cache(None)
    def number(word,S):
        if not word:
            return len(set(S)|{i+1 for i in S}) if paired else len(S)
        return sum(number(word[:-1],w) for w in split(S,digits[word[-1]]) if w)
    bank=[]
    for a,b in zip(cuts,cuts[1:]):
        x=(a+b)/2
        u,v=x.numerator,x.denominator
        word=()
        row=[2 if paired else 1]
        actual={0,1} if paired else {0}
        for j in range(n):
            # Compute the open cell by exact integer comparisons.
            h=bisect_right(base,Q(u,v))-1
            word+=(h,)
            row.append(number(word,(0,)))
            if j<5:
                actual={3*z+d for z in actual for d in digits[h]}
                check(len(actual)==row[-1])
            u*=3
            v*=2 if u<4*v else 4
            # After tripling u, divide by 2 or 4 to restore [1,2).
            check(v<=u<2*v)
        bank.append(row)
    number.cache_clear()
    return cuts,bank


def distinct_cost(kinds,n):
    cuts,bank=costbank(kinds,n)
    beta=list(map(max,zip(*bank)))
    tau=Q(beta[-1],3**n)
    check(tau<1)
    z=sum(Q(m,3**j) for j,m in enumerate(beta[:-1]))
    print('rows, depth, cells, max corrections, rate and sum upper millionths',
          len(kinds),n,len(bank),beta[-1],-(-tau*10**6//1),-(-z/(1-tau)*10**6//1))
    return cuts,bank,z,tau


def extra(kinds,n):
    _,_,mass,tau=distinct_cost(kinds,n)
    cuts,bank=costbank(kinds,n,True)
    events=defaultdict(int)
    for r in range(R+1):
        for a,b in params(r):
            lo=dy(9*a*b)
            hi=lo*Q((a+1)*(b+1),a*b)
            # Cover the closed interval by open cells meeting it in
            # positive length. Endpoints alone have zero limiting mass.
            idx=[i for i,(x,y) in enumerate(zip(cuts,cuts[1:]))
                 if any(x<hi/f and y>lo/f for f in (1,2))]
            check(idx)
            best=[max(bank[i][j] for i in idx) for j in range(n)]
            for j,num in enumerate(best):
                h=9*a*b*3**j
                events[dy(h)]+=Q(num,1<<h.bit_length())
    total=sum(events.values())
    # For each phase d, best/2^(floor(log2 h)+1) is present before
    # its jump and twice that after its jump.
    current=total
    sup=current
    arg=Q(1)
    for x,z in sorted(events.items()):
        current+=z
        if current/x>sup:
            sup=current/x
            arg=x
    check(current==2*total)
    print("cutoff jumps, maximizing phase",len(events),arg)
    val=2*180*sup
    tail=Q(4*180,9)*(Q(285,10**6)*mass*tau/(1-tau)+Q(3,96*160*R)*mass/(1-tau))
    print("main, tail, total, septuple upper millionths",
          *[-(-y*10**6//1) for y in (val,tail,val+tail,(val+tail)*Q(7,6))])
    return val+tail

def test_more():
    start=[(5,4,-4),(10,11,2),(19,27,8),(3,11,2)]
    check([profile(z) for z in start]==bands)
    print(menu(3))
    check(len(menu(3))==8 and len(menu(5))==12)
    usual=extra(start,53)
    check(usual<Q(99,1000) and usual*Q(7,6)<Q(115,1000))
    enlarged=extra(menu(3),106)
    check(enlarged<Q(513,1000) and enlarged*Q(7,6)<Q(598,1000))
    _,_,_,rate=distinct_cost(menu(5),106)
    check(rate<Q(666,1000))


def sample():
    # Compare direct summation over all included widths with floor cutoff.
    for a,b in params(2):
        for j in range(8):
            h=9*a*b*3**j
            for k in range(6):
                for delta in (-1,0,1):
                    y=(h<<k)+delta
                    s=sum(2**n for n in range(7) if h<<n<=y)
                    check(s==2**((y//h).bit_length())-1)
    check(multiplicity(Q(11,8))==4 and multiplicity(Q(13,8))==2)


if __name__=='__main__':
    sample()
    coefficients()
    test_more()
