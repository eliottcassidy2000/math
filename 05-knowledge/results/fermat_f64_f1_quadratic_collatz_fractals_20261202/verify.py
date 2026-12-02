from collections import Counter

def cycles(p,n,restrict=False):
    q=p**n
    z=pow(2,-1,q)
    t=lambda u: (3*u*u-u-2)*z%q
    seen=set()
    out=Counter()
    for i in range(q):
        if i in seen or (restrict and i%p not in (0,1,p-1)): continue
        m,j=0,i
        while j not in seen:
            seen.add(j); m+=1; j=t(j)
        assert j==i
        out[m]+=1
    return out
for n in range(1,9):
    want={3:min(27,3**(n-1))} | {3**k:18 for k in range(2,n-2)}
    assert cycles(3,n)==want
for n in range(1,5):
    assert cycles(17,n,True)=={3:1} | {24*17**j:2 for j in range(n-1)}

assert pow(35,8,17)==pow(8,8,17) and pow(35,8,289)!=pow(8,8,289)
def mul(a,b):
    c=0
    while b:
        if b&1: c^=a
        b>>=1; a<<=1
        if a&64: a^=67
    return c
def power(a,n):
    b=1
    while n:
        if n&1: b=mul(b,a)
        a=mul(a,a); n>>=1
    return b
assert len({power(2,i) for i in range(63)})==63 and power(2,63)==1
D=[i for i in range(21) if (lambda a:a^power(a,4)^power(a,16))(power(2,i))==0]
assert D==[3,6,7,12,14]
assert Counter((a-b)%21 for a in D for b in D if a!=b)=={i:1 for i in range(1,21)}

def step(x):
    return (3*x-1)//2 if x&1 else x//2
answers=[]
for j in range(11):
    k=2**j; a=(1<<k)+1
    if j>=1:
        b=a
        for i in range(k):
            assert b==3**i*2**(k-i)+1 and b&1
            b=step(b)
        assert not b&1 and step(b)==(3**k+1)//2
        assert step(b)%63==(5 if j&1 else 41)
    for i in range(10000):
        if a in (1,5,17): break
        a=step(a)
    assert a in (1,5,17)
    answers.append(a)
assert answers==[1,5,17,17,17,17,17,1,1,5,5]
