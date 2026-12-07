from itertools import product
from fractions import Fraction
from math import isqrt,log

def read(w):
    H=P=e=0
    H=1
    for bit in w:
        b=int(bit)
        if not b:H+=P+e
        P=2*P+b;e=b
    return H,P,e
def rows(n,mask):
    a=[0]*n;j=0
    for u in range(n):
        for v in range(u+1,n):
            if mask>>j&1:a[u]|=1<<v
            else:a[v]|=1<<u
            j+=1
    return a
def hp(a):
    n=len(a); F=(1<<n)-1;d=[[0]*n for _ in range(1<<n)]
    for i in range(n):d[1<<i][i]=1
    for M in range(1<<n):
        for i in range(n):
            if not d[M][i]:continue
            W=a[i]&~M
            while W:
                t=W&-W;W-=t
                d[M|t][t.bit_length()-1]+=d[M][i]
    return sum(d[F])
def from_word(w):
    n=len(w);a=[sum(1<<j for j in range(i+1,n)) for i in range(n)]+[0]
    for i,b in enumerate(w):
        if b=='1':a[-1]|=1<<i
        else:a[i]|=1<<n
    return a
assert {w:hp(from_word(w)) for w in ["10","100","110","1100","11000","1000","1010","10000","10100","110000"]}=={
    "10":3,"100":5,"110":5,"1100":11,"11000":23,
    "1000":9,"1010":9,"10000":17,"10100":19,"110000":47}
A={}
for n in range(2,15):
    for bits in product('01',repeat=n-2):
        w='1'+''.join(bits)+'0'
        if n<=7:assert read(w)[0]==hp(from_word(w))
        h,p,e=read(w)
        assert 2**(n-2)<h<2**n
        R=int(''.join('1' if b=='0' else '0' for b in w[::-1]),2)
        assert abs(Fraction(p*R,2**n)-h)<=n+1
        A[h]=w
assert all(h not in A for h in [7,13,21,29,35,41,43])
for n in range(2,11):
    for bits in product('01',repeat=n-1):
        w='1'+''.join(bits)
        h,p,e=read(w);c=h-p+e
        core=w.rstrip("0")
        assert (c==1)==(core=="1")
        assert (c==-1)==(core in ("11","101"))
for p,a in [(2,-2),(3,-1),(5,1),(11,1),(23,-1)]:
    count=sum((y*y+y-x**3+x*x+10*x+20)%p==0 for x in range(p) for y in range(p))
    assert p-count==a
for m in [8,12]:
    k=sum(1 for h in A if h<1<<m)
    print("single-apex fraction of odd heights below",1<<m,":",Fraction(k+1,1<<(m-1)))
print("All transfer, bound, small-arithmetic, and marked junction checks passed.")

both=set()
for a in range(1,9):
    for b in range(1,9):
        w='1'*a+'0'*b
        H=read(w)[0]
        assert H==(2**a-1)*(2**b-1)+2
        obtained={read(w[:j]+str(e)+w[j:])[0]-2*H
                  for j in range(len(w)+1) for e in (0,1)}&{-1,1}
        expected=set()
        if a==2 or b==2 or (a,b) in [(1,3),(3,1)]:expected.add(1)
        if a==1 or b==1 or abs(a-b)==1:expected.add(-1)
        assert obtained==expected,(a,b,obtained,expected)
        if obtained=={-1,1}:both.add(H)
assert both=={5,9,23}
for m in range(1,30):
    w0='1'*m+'0'+'0'*m;w1='1'*m+'1'+'0'*m
    H=read(w0)[0]
    assert read(w1)[0]==H
    assert read(w0[:m+1]+'1'+w0[m+1:])[0]==2*H-1
    assert read(w1[:m+1]+'1'+w1[m+1:])[0]==2*H+(2**m-3)
for a,h in [([18,8,3,5,14],13),([48,33,3,7,14,28],41),([48,41,3,5,14,28],43)]:
    assert hp(a)==h
print("All rectangle signed branches and the neutral-border family verified.")

for a in range(3,10):
    w='1'*a+'0'*(a+1); H=read(w)[0]; goal=2*H+1
    for j in range(len(w)+1):
        for e in '01':
            z=w[:j]+e+w[j:]
            assert read(z)[0]!=goal
            for i in range(len(z)+1):
                for f in '01':
                    assert read(z[:i]+f+z[i:])[0]!=goal
    for A,B in [(a,a),(a+1,a-1)]:
        X,Y=2**A,2**B
        assert read('1'*(A+1)+'0'*B+'10')[0]==6*X*Y-2*X-3*Y+5
        assert read('1'*A+'0'*(B+1)+'10')[0]==6*X*Y-X-6*Y+5
        assert read('1'*A+'0'*B+'110')[0]==5*X*Y-X-5*Y+7
        assert read('1'*A+'0'*B+'100')[0]==7*X*Y-X-7*Y+7
        for k in range(1,B):
            K=2**k
            assert read('1'*A+'0'*k+'1'+'0'*(B-k)+'10')[0]==6*X*Y-X-6*Y+5-(X-1)*K+3*Y//K
        for j in range(1,A):
            K=2**(A-j)
            assert read('1'*j+'0'+'1'*(A-j)+'0'*B+'10')[0]==6*X*Y-2*X-3*Y+5-3*K*Y+K+X//K
print("Two-insertion exclusion and its formulas verified on the declared balanced controls.")

def witnesses(h):
    return ['1'+''.join(bits)+'0' for n in [h.bit_length(),h.bit_length()+1]
            for bits in product('01',repeat=n-2)
            if read('1'+''.join(bits)+'0')[0]==h]
for m in range(1,25): assert read('1001'+'0'*m+'10')[0]==27*2**m-1
for h,target,number_of_words,number_of_deletions in [(107,215,2,6),(467,935,2,0),
                                                    (1955,3911,2,0),(8003,16007,0,0)]:
    W=witnesses(target)
    assert len(W)==number_of_words
    assert sum(read(w[:j]+w[j+1:])[0]==h for w in W for j in range(len(w)))==number_of_deletions
print("The re-encoding at 107 and the next three exact one-apex barriers verified.")

def add_apex(a,m):
    n=len(a)
    return [r|((not (m>>i&1))<<n) for i,r in enumerate(a)]+[m]
for a,m,t in [([92,17,154,34,104,135,46,91],127,933),
              ([186,124,73,112,132,148,49,78],16,935)]:
    assert hp(a)==467 and hp(add_apex(a,m))==t
print("Two eight-vertex representations of 467 with actual one-vertex signed successors verified.")
