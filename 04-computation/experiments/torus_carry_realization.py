"""Independent polynomial checks and two-apex exhaustive replay."""
from functools import lru_cache
from pathlib import Path
from itertools import combinations
from math import isqrt
from subprocess import run, check_output
from tempfile import TemporaryDirectory

def check(v):
    if not v:
        raise ArithmeticError("carry certificate")

def poly(T):
    """Cycle multiplicity by fixing the least vertex. Pack by deleting its cycle."""
    n=len(T)
    @lru_cache(None)
    def paths(S,u,v):
        if S==0:
            return (T[u]>>v)&1
        return sum(paths(S^(1<<i),i,v) for i in range(n) if (T[u]&S)>>i&1)
    def cyc(S):
        a=(S&-S).bit_length()-1
        return paths(S^(1<<a),a,a)
    C={S:cyc(S) for S in range(1<<n) if S.bit_count()%2 and S.bit_count()>=3}
    @lru_cache(None)
    def pp(S):
        if S==0:
            return (1,)
        a=S&-S
        v=list(pp(S-a))+[0]
        for X in C:
            if X&a and X&S==X and C[X]:
                for i,m in enumerate(pp(S^X)):
                    v[i+1]+=C[X]*m
        return tuple(v)
    Z=pp((1<<n)-1)[:n//3+1]
    paths.cache_clear()
    pp.cache_clear()
    return Z

def word(x):
    bits=bin(x)[2:]
    n=len(bits)
    T=[(1<<n)-(2<<i)+((c=='0')<<n) for i,c in enumerate(bits)]
    return T+[sum((c=='1')<<i for i,c in enumerate(bits))]

def join(x):
    A=word(6)
    B=word(x)
    B=[sum((c>>i&1)<<j for j,c in enumerate(B)) for i in range(len(B))]
    T=[a+(((1<<len(B))-1)<<len(A)) for a in A]+[b<<len(A) for b in B]
    T[len(A)-1]^=1<<(len(T)-1)
    T[-1]^=1<<(len(A)-1)
    return T

def cross(m):
    T=[2,4,1,16,32,8]
    for i in range(3):
        for j in range(3):
            a,b=(i,j+3) if m>>(3*i+j)&1 else (j+3,i)
            T[a]|=1<<b
    return T

def two(k):
    T=[2,0]+[128-(1<<(i+3)) for i in range(5)]
    for i in range(5):
        for j in range(2):
            a,b=(j,i+2) if k>>(2*i+j)&1 else (i+2,j)
            T[a]|=1<<b
    return T

def check_all():
    check(poly([158,44,216,112,226,69,131,42])==(1,185,54))
    check((1+2*185+4*54)*3**4==47547)
    ex=[poly(cross(m)) for m in range(1,511)]
    check(min(z[1] for z in ex)==6 and (1,6,1) in ex)
    print("Mixed masks, minimum, attaining (1,6,1)",len(ex),6,ex.count((1,6,1)))
    for n in (1,2,3):
        X=11<<n
        Z=poly(join(X))
        Y=poly(word(6*X))
        check(Z[:3]==(1,4*X+1,X-8) and not any(Z[3:]))
        check(Y[:2]==(1,3*X-8) and not any(Y[2:]))
        print("Input, carried output",Z,Y)
    T=[sum(1<<j for j in range(11) if (j-i)%11 in (1,3,4,5,9)) for i in range(11)]
    Z=poly(T)
    check(Z==(1,21169,10879,1155))
    W=(1,Z[1]//2+Z[2],Z[3])
    check(W==(1,21463,1155))
    d=W[1]**2-4*W[2]
    check(isqrt(d)**2<d)
    print("Paley and carry",Z,W,"heights",sum(t<<i for i,t in enumerate(Z)),sum(t<<i for i,t in enumerate(W)))
    with TemporaryDirectory() as d:
        exe=Path(d)/"replay"
        run(["c++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),"-o",str(exe)],check=True)
        data=check_output([str(exe)],text=True).splitlines()
    check(len(data)==1025)
    for k in range(1024):
        check(poly(two(k))[1:]==tuple(map(int,data[k].split())))
    ns=list(map(int,data[-1].split()))
    check(len(ns)==20 and ns[-1]==0)
    print("Checked 1024 unrestricted five-site chains against subset counts")
    print("Survivors at widths 1 through 19",ns[:-1])
    print("Exact Paley carry hits",ns[-1])

if __name__=="__main__":
    check_all()
