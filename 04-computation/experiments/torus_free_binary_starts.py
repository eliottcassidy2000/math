"""Exact checks for research/torus-free-binary-starts.md, Python 3.10+."""
from collections import Counter
from itertools import combinations, permutations
from math import gcd, isqrt

from torus_return_heights import apply, brute, check, extend, loop, strong
from torus_fano_children import LETTERS, WORDS

T0 = [182,204,184,241,226,194,133,0]
T1 = [182,204,168,241,198,210,133,0]
ROOT, PORT = 0, 4
Q = 25366448111847648


def reverse(T):
    # A transpose, also valid after freeing entry to ROOT.
    return [sum(((v>>j)&1)<<i for i,v in enumerate(T)) for j in range(len(T))]


def free(T):
    return [v | (1 if i!=ROOT else 0) for i,v in enumerate(T)]


def word(x):
    return format(2*x+1,"b")[::-1].translate(str.maketrans("01","PK"))


def make(T,x):
    U = reverse(extend(reverse(T),PORT,word(x))[0])
    return extend(U,ROOT,"MK")


def P(x):
    y = 0
    while x:
        x,b = divmod(x,2)
        y += b*(x+x%2)
    return y


def counts(x):
    y = P(2*x+1)//2
    return 2702+3406*x-666*y,7758+9756*x-1908*y


def expansion(T,x):
    h,g = (apply(brute(reverse(A),PORT),word(x))[0] for A in (T,free(T)))
    return h+2*g,h


def direct(T,r):
    """Independent enumeration on actual small extended tournaments."""
    def count(S,U):
        def dfs(M,out):
            if not M:
                return 1
            v = 0
            choices = M & out
            while choices:
                b = choices & -choices
                choices -= b
                v += dfs(M^b,U[b.bit_length()-1])
            return v
        return dfs(S,S)
    M = (1<<len(T))-1
    C = [v|(1<<r) for v in T]
    return count(M,T),count(M^(1<<r),T),count(M,C)


def profiles():
    check([(i,j) for i,j in combinations(range(8),2) if (T0[i]^T1[i])>>j&1]
          ==[(2,4),(4,5)])
    for i,T in enumerate((T0,T1)):
        check(strong([v&127 for v in T[:7]]) and T[-1]==0)
        check(all(v>>7 for v in T[:7]))
        a,b = (brute(reverse(V),PORT) for V in (T,free(T)))
        print("Core and free-entry profiles",a,b)
        check(a==(135+6*i,21,231,45) and b==(536-6*i,94-4*i,736,144))
        for V,pr in ((T,a),(free(T),b)):
            A = reverse(V)
            p = [s for s in permutations(range(8))
                 if all(A[j]>>k&1 for j,k in zip(s,s[1:]))]
            check(len(p)==pr[0] and sum(s[-1]==PORT for s in p)==pr[1])
            check(direct(A,PORT)==(pr[0],pr[3],pr[2]))
        for x in range(16):
            V,j = make(T,x)
            c,d = counts(x)
            h = c+2*i-1
            g = 3*h-d
            check(strong(V) and expansion(T,x)==(h,g))
            check(direct(V,j)==(h,g,h))
            if x<4:
                check(brute(V,j)==(h,g,h,g))
    check(333*271-1703*53==-16)
    for x in range(1<<12):
        v = 2*x+1
        E = sum(2**(j-i-1)+(j==i+1) for i,j in combinations(
                [i for i in range(v.bit_length()) if v>>i&1],2))
        check(P(v)==E and E%2==0 and 0<=E<=2*x)
    print("Inputs 8,9,1000,1001 (midpoint,scale)", [counts(x) for x in (8,9,1000,1001)])


def barycentre():
    # Match sum, reverse sum and sum of weighted bit pairs simultaneously.
    total = 0
    for n in range(3,9):
        R = [int(format(x,f"0{n}b")[::-1],2) for x in range(2**n)]
        z = [(x,R[x],P(x)) for x in range(2**n)]
        pairs = {}
        for x,y in combinations(z,2):
            pairs.setdefault(tuple(a+b for a,b in zip(x,y)),[]).append((x[0],y[0]))
        out = []
        for t in range(2**n):
            for c in range(t+1,2**n):
                for a,b in pairs.get(tuple(3*x-y for x,y in zip(z[t],z[c])),[]):
                    if b<c and {(i-t)%7 for i in (a,b,c)}=={1,2,4}:
                        out.append((a,b,c,t))
        check(not out if n<8 else sorted(out)==[(69,119,205,131),(155,193,219,189),
                                                 (162,187,230,193)])
        total += len(out)
    print("All first Fano triples of width eight",sorted(out))
    check(total==3)
    for a,b in ((6,2),(10,2),(11,8),(9,4)):
        check(P(a)==b)
    for m in range(1,12):
        for u in range(2**m):
            rev = int(format(u,f"0{m}b")[::-1],2)
            group = [69,119,205,131]
            C,D = zip(*(counts((t<<(m+1))+u) for t in group))
            check(sum(C)==4*C[-1] and sum(D)==4*D[-1])
            for t in group:
                check(P((t<<(m+2))+2*u+1)==P(2*u+1)+P(t)+2*(2**m+rev)*t)
            if rev%7==3:
                check([(v-C[-1])%7 for v in C[:-1]]==[4,2,1])
    digits = []
    for order in WORDS:
        s,b,q = loop("".join(LETTERS[z] for z in order))
        check((s,q)==(1,Q) and b%14==0)
        digits.append(b//2)
    check(len(set(digits))==30 and Counter(t%3 for t in digits)=={0:10,1:10,2:10})
    print("Ternary digit multiplicities",sorted(Counter(t%3 for t in digits).items()))


def sieve():
    # Values outside 3,7,p have to divide 345, 341, or 349.
    # At p remove factors 3 and 7 from 343,347,339,351.
    check(all(all(x%d for d in range(2,isqrt(x)+1)) for x in (13,23,31,113,347,349)))
    big = {v*w for v in (1,31,349) for w in (1,13,113)}
    big |= {v*w for v in (1,23,31,349) for w in (1,347)}
    for m,k in ((1001,30),(1729,18)):
        check(3344*(2**12-1)%m==0 and pow(3,k,m)==1)
        d = {((3344<<r)-205)%m for r in range(12)}
        alive = sorted(c for c in big if d & {c*3**a%m for a in range(k)})
        print("Modulus, residues, surviving cofactors",m,sorted(d),alive)
        check(alive==([31,113,3503,4537,121103] if m==1001 else []))
    check(all(gcd((3344<<r)-205,5*7*11)==1 for r in range(12)))
    check(3344*(2**12-1)%(5*7*11)==0)


def outside(N):
    d = 3139
    while d<=2*N+347:
        if any((2*(N+e)+s*345)%d==0 for s in (-1,1) for e in (-1,1)):
            return False
        d = 2*d+205
    return True


def isprime(n):
    return n>=2 and all(n%t for t in range(2,isqrt(n)+1))


def port(v):
    check(v>=3 and v%2==1)
    bits = bin(v-1)[2:][::-1]
    h = 1+sum((1<<(j-i-1))+(j==i+1)
              for i,j in combinations(range(len(bits)),2) if bits[i]+bits[j]=="01")
    check(h==v-P(v-1))
    return h


def exact():
    for x,u,v in ((1792,145,106207),(1708,11,1228877),(4495,37,826609),
                  (536905,3031,1488243)):
        C,D = counts(x)
        p = C-1
        check(isprime(p) and port(u)*port(v)+2*u*v==7*p)
        check(outside(p) and outside(7*p))
        for i,T in enumerate((T0,T1)):
            check(expansion(T,x)==(p+2*i,3*(p+2*i)-D))
            check(strong(make(T,x)[0]))
        print("Address, p, residue, 7p, two ports",x,p,p%864,7*p,(port(u),u),(port(v),v))
    parent = [counts(t*4096+329)[0]-1 for t in (69,119,205)]
    check(sum(parent)==3*1547564549 and [x%7 for x in parent]==[3,1,0])
    print("Fano parents",parent,"child",sum(parent)//3)
    check(counts(301)[0]-1==857411 and counts(1996)[0]-1==7*857411 and isprime(857411))
    check(isprime(5441) and isprime(5443) and counts(1)[0]==5442)
    t,u = 28031,1406
    check(P(t)==27888 and P(7*t)==121482)
    check(6*(counts(u)[0]-1)==333*(7*P(t)-P(7*t)))
    check(isprime(333909888383) and outside(333909888383) and outside(7*333909888383))
    for r in range(12,101):
        z = (333915082850<<(r-12))-5194467
        check(counts((t<<r)+u)[0]-1==z and counts((7*t<<r)+u)[0]-1==7*z)
        check(counts((7*t<<r)+u)[1]-7*counts((t<<r)+u)[1]==14472)
    check(3406*(-555)-666*(-3033)==6*2701*8)
    check(9756*(-555)-1908*(-3033)==6*7758*8)
    check(abs(1703*954-4878*333)==288)
    print("Synchronized ray, first p and 7p",333909888383,7*333909888383)


if __name__=="__main__":
    profiles()
    barycentre()
    sieve()
    exact()
