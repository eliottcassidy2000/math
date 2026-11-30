from collections import defaultdict
from itertools import combinations,permutations
from functools import cache
def join(A,B):
    n,m=len(A),len(B)
    return tuple(x|(((1<<m)-1)<<n) for x in A)+tuple(x<<n for x in B)
def cayley(n,steps):return tuple(sum(1<<j for j in range(n) if (j-i)%n in steps) for i in range(n))
def cover(A,k=3):
    n=len(A); full=(1<<n)-1
    @cache
    def f(S,v):
        if not S:return 1
        q=S;r=0
        while q:
            b=q&-q;q-=b
            u=b.bit_length()-1
            if (A[u]>>v)&1:r+=f(S-b,u)
        return r
    @cache
    def h(S):
        return sum(f(S^(1<<i),i) for i in range(n) if S>>i&1) if S else 1
    @cache
    def cv(S,r):
        if r==1:return h(S) if S else 0
        t=S;out=0
        while t:
            out+=h(t)*cv(S^t,r-1);t=(t-1)&S
        return out
    return tuple(cv(full,i) for i in range(1,k+1))

def enumer(n):
    E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
    for t in range(1<<len(E)):
        A=[0]*n
        for i in range(n-1):A[i]|=1<<(i+1)
        for k,(i,j) in enumerate(E):
            if t>>k&1:A[j]|=1<<i
            else:A[i]|=1<<j
        yield tuple(A)
def is_strong(A):
    n=len(A); allv=(1<<n)-1
    for i in range(n):
        r=1<<i
        for _ in range(n):
            for j in range(n):
                if r>>j&1:r|=A[j]
        if r!=allv:return False
    return True

def profile(A):
    h,s=cover(A,2);return h,s+2*h

def strong_catalogue():
    def pathmasks(A):
        n=len(A);coords=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
        def paths(left,p):
            if not left:
                yield sum(((A[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(coords));return
            q=A[p[-1]]&left
            while q:
                b=q&-q;q-=b
                yield from paths(left-b,p+(b.bit_length()-1,))
        for i in range(n):yield from paths(((1<<n)-1)^(1<<i),(i,))
    result=defaultdict(set)
    for n in range(1,8):
        seen=set()
        for mask,A in enumerate(enumer(n)):
            if mask in seen:continue
            seen.update(pathmasks(A))
            if is_strong(A):
                h,b=profile(A)
                if h in (1,3,5,9,25):result[h].add((n,b))
    return dict(result)

def three_cycle_blocks(A,B,C):
    sizes=(len(A),len(B),len(C)); off=(0,sizes[0],sizes[0]+sizes[1])
    acc=[]
    for i,T in enumerate((A,B,C)):
        j=(i+1)%3
        acc.extend((x<<off[i])|(((1<<sizes[j])-1)<<off[j]) for x in T)
    return tuple(acc)

def tr(n):return tuple(((1<<n)-1)^((1<<(i+1))-1) for i in range(n))
def direct_ex(A,B,I):
    m,n=len(A),len(B);mask=(1<<m)-1
    return tuple(a | ((((1<<n)-1)^I)<<m) for a in A)+tuple((b<<m)|(mask if I>>i&1 else 0) for i,b in enumerate(B))
def matching(E,I):
    out=[o for o,a in enumerate(E) if not I>>o&1]
    def rec(k,left):
        if k==len(out):return 0
        v=rec(k+1,left); nxt=left&E[out[k]]
        while nxt:
            b=nxt&-nxt;nxt-=b
            v=max(v,1+rec(k+1,left-b))
        return v
    return rec(0,I)

def runs(A,k):
    n=len(A)
    @cache
    def rec(last, left):
        if not left:return 0
        q=A[last]&left;r=-n
        while q:
            b=q&-q;q-=b;i=b.bit_length()-1
            r=max(r, int(i<k<=last)+rec(i,left-b))
        return r
    return max(int(i<k)+rec(i,((1<<n)-1)^(1<<i)) for i in range(n))

def main():
    specs=[(3,(1,),3),(5,(1,2),5),(7,(1,2,4),21),(7,(1,2,3),7)]
    for n,steps,g in specs:
        a=cover(cayley(n,steps),3)
        print('normalized covers',n,steps,tuple(x//g for x in a))
    cat=strong_catalogue()
    print('strong sizes and 2-bin values:',sorted((h,sorted(v)) for h,v in cat.items()))
    C3=cayley(3,(1,));C5=cayley(5,(1,2))
    lifts=(tr(2),join(C3,tr(1)))
    check(cover(lifts[0])==(1,2,0))
    check(cover(lifts[1])==(3,18,36))
    # Eligible strong factors of 9 are one 9 or two 3; of 25 one 25 or two 5.
    for n,b0,target,f in [(7,96,9,3),(7,284,25,5)]:
        poss=set(b for _,b in cat[target]); poss.update(b*c for _,b in cat[f] for _,c in cat[f])
        check(not any(b0%b==0 and ((b0//b)&(b0//b-1))==0 for b in poss))
        print('2-bin candidate base values at height',target,sorted(poss),'reject',b0)
    for B,R,g in ((C3,lifts[0],3),(C5,lifts[1],5)):
        for k in (1,2):
            x=cover(three_cycle_blocks(B,tr(k),tr(k)),1)[0]//g
            y=cover(three_cycle_blocks(R,tr(k),tr(k)),1)[0]
            check((x==y)==(k==1))
            print('balanced exterior size',k,'quotient and replacement',x,y)
    total=0
    for n in range(1,5):
        for E in enumer(n):
            for I in range(1<<n):
                for B,R,g in ((C3,lifts[0],3),(C5,lifts[1],5)):
                    mu=matching(E,I)
                    T=direct_ex(B,E,I);U=direct_ex(R,E,I)
                    check(runs(T,len(B))==min(len(B),1+mu))
                    if mu<=1:check(cover(T,1)[0]==g*cover(U,1)[0])
                    total+=1
    print('matching guard instances:',total)
def check(x):
    if not x:raise AssertionError('exact replay failed')
if __name__=='__main__':main()
