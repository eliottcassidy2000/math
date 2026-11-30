from itertools import combinations
from functools import cache

def hp(A):
    n=len(A)
    @cache
    def dp(S,v):
        if not S:return 1
        q=A[v]&S; r=0
        while q:
            b=q&-q;q-=b
            r+=dp(S^b,b.bit_length()-1)
        return r
    return sum(dp(((1<<n)-1)^(1<<v),v) for v in range(n))

def tournament(n,mask,E):
    A=[0]*n
    for i in range(n-1):A[i]|=1<<(i+1)
    for k,(i,j) in enumerate(E):
        if mask>>k&1:A[j]|=1<<i
        else:A[i]|=1<<j
    return tuple(A)

def paths(A):
    n=len(A)
    def go(S,p):
        if not S:yield p; return
        q=A[p[-1]]&S
        while q:
            b=q&-q;q-=b
            yield from go(S^b,p+(b.bit_length()-1,))
    for i in range(n):yield from go(((1<<n)-1)^(1<<i),(i,))

def maskof(A,p,E):
    return sum(((A[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(E))

def guard(A,v):
    n=len(A); I=((1<<n)-1)^A[v]^(1<<v)
    c=0; b=0
    for i in range(n):
        if A[v]>>i&1:
            j=A[i]&I
            if j:
                c+=1
                b|=j
    return min(c,b.bit_count())<=1

def double(A,v):
    n=len(A); B=list(A)+[A[v]]
    B[v]|=1<<n
    for i in range(n):
        if A[i]>>v&1:B[i]|=1<<n
    return tuple(B)

def coeff(A,v):
    return (hp(double(A,v))-hp(A))//2

def main():
    found={}
    for n in range(4,9):
        E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
        seen=set(); candidates=0; diffs={}
        for m in range(1<<len(E)):
            if m in seen:continue
            A=tournament(n,m,E); l=0
            for p in paths(A):seen.add(maskof(A,p,E));l+=1
            if l not in (105,309):continue
            for v in range(n):
                if not guard(A,v):continue
                a=coeff(A,v)
                target={105:87,309:259}[l];candidates+=1
                diff=abs(a-target)
                if diff<diffs.get(l,10**12):
                    diffs[l]=diff
                    print('nearest',n,l,a,'root',v,'rows',A,flush=True)
                if a==target and l not in found:
                    found[l]=A,v
                    print('WIN',n,l,a,v,A,flush=True)
        print('finished',n,'candidate roots',candidates,flush=True)
    print(found)
if __name__=='__main__':main()
