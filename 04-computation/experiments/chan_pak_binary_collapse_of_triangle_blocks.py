"""Integer checks of binary collapse, double-triangle slots and common parents."""
from itertools import product, permutations
from math import isqrt
from collections import Counter
from functools import lru_cache


def check(ok):
    if not ok:
        raise ArithmeticError("triangle collapse test failed")


def rc(s):
    return ''.join(str(1-int(c)) for c in s[::-1])


def g(s):
    p,h=0,1
    for z in s:
        if z=='0':
            h+=p+(p&1)
        p=2*p+int(z)
    return h


def graph(parts):
    # For a two-bit block use the directed triangle 0->1->2->0.
    # Its first two vertices must survive as the indicated two-bit word.
    n=sum(2*len(w)-1 for w in parts)
    t=[0]*(n+1)
    x=0
    removed=0
    for w in parts:
        word=w if len(w)==1 else w+'1'*int(w=='11')+'0'*int(w!='11')
        if w=='10':
            word='101'
        check(sum(map(int,word))==int(w,2))
        for b in word:
            t[x]=(1<<n)-(2<<x)
            if b=='1':
                t[n]|=1<<x
            else:
                t[x]|=1<<n
            x+=1
        if len(w)==2:
            removed|=1<<(x-1)
            t[x-3]^=1<<(x-1)
            t[x-1]^=1<<(x-3)
    kept=[i for i in range(n+1) if not (removed>>i&1)]
    for a,i in enumerate(kept[:-1]):
        check(all(t[i]>>j&1 for j in kept[a+1:-1]))
        check(t[n]>>i&1==int(''.join(parts)[a]))
    for i in range(n+1):
        for j in range(n+1):
            check((t[i]>>j&1)+(t[j]>>i&1)==int(i!=j))
    return t


def count(t):
    @lru_cache(None)
    def tails(i,s):
        if not s:
            return 1
        h=0
        v=s&t[i]
        while v:
            b=v&-v
            h+=tails(b.bit_length()-1,s-b)
            v-=b
        return h
    h=sum(tails(i,(1<<len(t))-1-(1<<i)) for i in range(len(t)))
    tails.cache_clear()
    return h


def split(parts):
    # Every path is a before-apex and an after-apex sequence. Within
    # either sequence all nonempty blocks must occur in ordinal order.
    # Keep whether the last before vertex can enter the apex, and
    # whether an admissible after sequence has already started.
    t=graph(parts)
    apex=len(t)-1
    states=Counter({(True,False):1})
    v=0
    for w in parts:
        size=2*len(w)-1
        nxt=Counter()
        for a in permutations(range(v,v+size)):
            for cut in range(size+1):
                if not all(t[x]>>y&1 for seq in (a[:cut],a[cut:])
                           for x,y in zip(seq,seq[1:])):
                    continue
                for (entry,exit_started),weight in states.items():
                    if cut<size and not exit_started and not (t[apex]>>a[cut]&1):
                        continue
                    key=(bool(t[a[cut-1]]>>apex&1) if cut else entry,
                         exit_started or cut<size)
                    nxt[key]+=weight
        states=nxt
        v+=size
    return states[True,False]+states[True,True]


def formula(parts):
    power=3**sum(len(w)==2 for w in parts)
    h=power*g(''.join(parts))
    p=0
    previous=None
    for w in parts:
        j=int(w,2)
        if len(w)==2:
            h+=power*(int(w[::-1],2)-j)*p
            h+=2*(power//3)*(j in (1,2))-2*power*(j==2)
        if previous is not None:
            a=2**len(previous)-1
            b=2**len(w)-1
            h+=(power//(a*b))*int(previous,2)*(b-j)
            h-=power*(previous[-1]=='1' and w[0]=='0')
        p=(p<<len(w))+j
        previous=w
    return h


def small():
    alphabet=['0','1','00','01','10','11']
    total=0
    for length in range(1,5):
        for parts in product(alphabet,repeat=length):
            k=sum(len(x)==2 for x in parts)
            if length+2*k>9:
                continue
            h=formula(parts)
            check(count(graph(parts))==h==split(parts))
            if k>=2:
                sig=sum(int(a,2)*int(b,2) for a,b in zip(parts,parts[1:])
                        if len(a)==len(b)==2)
                check((h+3**(k-2)*sig)%3**(k-1)==0)
            total+=1
    print('all block lists of length 1..4 on at most nine ordinary vertices',total)


def matches():
    total=0
    for a,b in product(range(1,81),repeat=2):
        for j,k in product(range(2),repeat=2):
            x=45*a+14-3*(a%2)-6*j
            y=27*b+16+3*(b%2)-6*k
            main=5*a==3*b and k==j+(a%2)
            other=(5*a==3*b+1 and j==1 and k==0)
            check((y-x==2)==(main or other))
            if y-x!=2:
                continue
            p,q=bin(a)[2:],bin(b)[2:]
            mid=str(1-j)+str(k)
            base=p+'0101'+mid+rc(q+'1001')
            left=list(p)+['01','01']+list(mid+rc(q+'1001'))
            right=list(q)+['10','01']+list(rc(p+'0101'+mid))
            check(formula(left)==9*g(base)+x and formula(right)==9*g(base)+y)
            total+=1
    print('all matches through prefix values 80',total)


def pairs():
    direct=0
    tested=0
    for r in range(1,61):
        for j in range(2-(r&1)):
            jp=j+(r&1)
            for w in ('','0','1','001','1010'):
                p,q=bin(3*r)[2:],bin(5*r)[2:]
                mid=str(1-j)+w+str(jp)
                b=p+'0101'+mid+rc(q+'1001')
                left=list(p)+['01','01']+list(mid+rc(q+'1001'))
                right=list(q)+['10','01']+list(rc(p+'0101'+mid))
                check(''.join(left)==b and ''.join(right)==rc(b))
                h=9*g(b)+135*r+14-3*(r&1)-6*j
                check(formula(left)==h==split(left) and formula(right)==h+2==split(right))
                check(h%9==(2 if r%2 else 5 if j==0 else 8))
                if r<=2 and not w:
                    check(split(list(b))==g(b))
                    print('direct r, J, word, pair',r,j,b,h,h+2,flush=True)
                    direct+=1
                tested+=1
    print('all pairs, direct pairs',tested,direct)


def primes():
    for r,j,w,h in [(1,0,'0000',2758529),(2,0,'0001',9926771),(2,1,'0100',9871289)]:
        p,q=bin(3*r)[2:],bin(5*r)[2:]
        mid=str(1-j)+w+str(j+(r&1))
        b=p+'0101'+mid+rc(q+'1001')
        left=list(p)+['01','01']+list(mid+rc(q+'1001'))
        right=list(q)+['10','01']+list(rc(p+'0101'+mid))
        check(split(list(b))==g(b))
        check(split(left)==formula(left)==h and split(right)==formula(right)==h+2)
        for x in (h,h+2):
            check(all(x%d for d in range(2,isqrt(x)+1)))
        print('two primes',r,j,w,g(b),h,h+2)


if __name__=='__main__':
    small()
    matches()
    pairs()
    primes()
