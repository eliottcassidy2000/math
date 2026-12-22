# Degree-six polynomial arc phase census: 3697 scalar phases, 289 coherent phases

December 22, 2026. Extends the degree-five census 6c7a30c54350d6818ccec28dccba3f907baedd4e (135 scalar phases), Hadamard's denominator theorem 2a745995e35c563e87762796a96edfee4d25292a, and Riemann's all-order compactness clock. This is a finite phase-bank theorem for the rational-tail exclusion, not a pi-specific approximation theorem.

Let S_d consist of binomial-coefficient vectors c=(c_1,...,c_d) modulo one for which f(j)=sum c_i binom(j,i) has centered norm <=3/25 for all integer j>=0. Let B_d be the subset with ALL pairwise circular distances between f(j) and f(k) <=3/25. Since f(0)=0, all centered values lie in [-.12,.12]; pairwise circular distance equals their ordinary distance there.

**Exact result.** |S_6|=3697, |B_6|=289. The only nonzero primary channels have primes 2,3,5,11,13. The 13-primary nonzero phases are exactly +/-j^6/13 modulo one, i.e. the quadratic character of F_13, introducing the *symmetric* Paley graph channel after the antisymmetric Paley tournament channel +/-j^5/11 of degree five. Unlike the latter, the new 13 channel fails even one multiplication-by-ten lock.

The scalar decimal successive survival counts (counting original vectors, not distinct images) are 3697,21,13,11,11; the coherent width counts are 289,11,9,7,7. After lock, the scalar survivors are nine ternary-period-three phases including zero and the two Paley(11) phases; the coherent survivors are just seven period-three phases. Every nonzero survivor fails the final J versus times-10^D seam.

## 1. Sharpened primary period bounds

Use the existing theorem that every c in S_d is rational, and isolate its p-primary components by CRT on the mutually coprime primary periods. This preserves the arc because all other primary polynomials have value zero at a multiple of their period.

Let p^t be a nonzero primary phase's minimal period, U its shift, Delta=U-1 and A=floor((d-1)/(p-1)). The triangular period computation in the degree-five proof gives
p^(t+floor((d-i)/(p-1))) Delta^i f=0 for i>=1;
thus each binomial coefficient has denominator dividing p^(t+A).

With H=p^(t-1), W=U^H-1, each term in W^3 has exponent m>=3 and coefficient valuation >=3(t-1)-floor((m-3)/(p-1)). Therefore W^3 f=0 if
2t>=3+floor((d-3)/(p-1)).
Here we combine the loss in that term with its own Delta^m annihilator, not the worst Delta^1 loss. W^3 f=0 is impossible at a minimal nonzero period: the restriction to each H progression is quadratic modulo one. Its real centered second differences lie in [-.48,.48], so their common residue has a unique real lift. They are literally constant; a bounded real quadratic progression is constant. Thus H would already be a period. This is the useful third-difference compression also found independently in the preceding peer arguments.

At d=6 the resulting (modulus, valid period) bounds for p=2,3,5 are (128,4),(27,3),(25,5). For p>6 one has p modulus, p period. Then Weil's additive-character bound (https://doi.org/10.1073/pnas.34.5.204) implies p<2(d-1)^2=50, since the real part of the complete character average is at least cos(.24 pi)>1/sqrt(2), while the normalized magnitude is <=(d-1)/sqrt(p). Thus only primes through 47 must be checked.

## 2. Exact integer replay

For the small p bounds (q,T) above impose the triangular period equations
sum_(i=1)^(d-k+1) binom(T,i)c_(k+i-1)=0 mod q, k=d,d-1,...,1.
With T|q the unknown coefficient has exactly T choices whenever the higher-coefficient contribution is divisible by T; check the resulting full cycle with the binomial Pascal recurrence. Counts:
- p=2: 4096 coefficient candidates, 31 pass.
- p=3: 729 candidates, 49 pass.
- p=5: 15625 candidates, 99 pass.

For primes p>6 enumerate the first six values in the allowed residue set (with f(0)=0), recover c by forward differences, check every value of its p-cycle. The only nonzero outcomes are p=11 and p=13, each with three phases including zero. In binomial coordinates mod 11 the two are +/- (1,8,7,9,10,0), representing +/- j^5. Mod 13 the two are +/- (1,10,7,0,6,5), representing +/- j^6.

Here is compact self-contained Python replay for the primary counts and all CRT combinations. Every calculation is over integers.
 
~~~python
from math import comb, prod, gcd
from itertools import product
from fractions import Fraction

d=6
def ok(v,q):
    return 25*min(v%q,(-v)%q)<=3*q
def vals(c,q,T):
    w=[0]+list(c)
    out=[0]
    for _ in range(T-1):
        for i in range(d): w[i]=(w[i]+w[i+1])%q
        out.append(w[0])
    return out
def centered(v,q):
    return v-q if 2*v>q else v
def small(q,T):
    c=[0]*(d+1)
    def rec(k):
        if not k:
            x=tuple(c[1:])
            if all(ok(v,q) for v in vals(x,q,T)): yield x
            return
        v=sum(comb(T,i)*c[k+i-1] for i in range(2,d-k+2) if i<=T)%q
        if v%T: return
        for u in range((-v//T)%(q//T),q,q//T):
            c[k]=u
            yield from rec(k-1)
    return list(rec(d))
def field(p):
    good=[v for v in range(p) if ok(v,p)]
    out=[]
    for y in product(good,repeat=d):
        row=[0]+list(y); c=[]
        while len(row)>1:
            row=[(b-a)%p for a,b in zip(row,row[1:])]
            c.append(row[0])
        if all(ok(v,p) for v in vals(c,p,p)): out.append(tuple(c))
    return out

data=[(128,4,small(128,4)),(27,3,small(27,3)),(25,5,small(25,5))]
for p in [7,11,13,17,19,23,29,31,37,41,43,47]:
    c=field(p)
    if len(c)>1: data.append((p,p,c))
    else: assert c==[(0,)*d]
assert [len(c) for q,T,c in data]==[31,49,99,3,3]
Q=prod(q for q,T,c in data)
A=[]
for q,T,C in data:
    L=[]
    for c in C:
        v=[centered(v,q) for v in vals(c,q,T)]
        L.append((min(v)*(Q//q),max(v)*(Q//q),
                  tuple(u*(Q//q) for u in c)))
    A.append(L)
S=set(); B=set()
def mix(i,lo,hi,c):
    if 25*hi>3*Q or -25*lo>3*Q: return
    if i==len(A):
        S.add(c)
        if 25*(hi-lo)<=3*Q: B.add(c)
        return
    for l,h,u in A[i]:
        mix(i+1,lo+l,hi+h,tuple((x+y)%Q for x,y in zip(c,u)))
mix(0,0,0,(0,)*d)
assert (len(S),len(B))==(3697,289)
def step(c): return tuple(10*x%Q for x in c)
def census(C):
    out=[len(C)]; v=list(C)
    for k in range(1,5):
        v=[step(c) for c in v if step(c) in C]
        out.append(len(v))
    return out
assert census(S)==[3697,21,13,11,11]
assert census(B)==[289,11,9,7,7]
stable=[c for c in S if all((tuple(pow(10,l,Q)*x%Q for x in c) in S) for l in range(5))]
assert len(stable)==11
def J(c): return tuple((x+y)%Q for x,y in zip(c,c[1:]+(0,)))
assert sum(J(c) in (c,step(c)) for c in stable)==1
~~~

The three small-grid enumerations and higher-prime first-value loops were independently executed in exact JS integer arithmetic; CRT counts, decimal survival and final seam were replayed separately. The above Python is an explicit portable description of the same enumeration.

CRT makes the extrema of independent centered primary components ADD. The total sum from the five nontrivial primary clocks is at most .60 in absolute value, so it cannot wrap back into the .12 arc. Thus a scalar-compatible tuple has max <=.12 and min >=-.12 exactly when its summed extrema satisfy those two constraints. For the coherent bank the stronger width test is max-min<=.12; since all pairwise phase choices occur, this is necessary as well as sufficient. No separate scanning of the product primary period is needed.

## 3. Named support decomposition

The scalar phase count splits by nonzero primary support:
empty 1; {2}30; {3}48; {2,3}500; {5}98; {2,5}440; {3,5}788; {2,3,5}1732; {11}2; {2,11}4; {13}2; {2,13}8; {3,13}16; {2,3,13}24; {5,13}4. These total 3697.

The width-coherent supports are much smaller:
empty 1; {2}14; {3}36; {2,3}108; {5}30; {2,5}40; {3,5}60. No 11 or 13 character fits the true .12 diameter. The decimal step kills the newly entered Paley(13) character since multiplying +/-1/13 by 10 produces the centered residue +/-3/13, outside the scalar arc. This is an exact distinction between the symmetric quadratic-residue clock at 13 and the antisymmetric one at 11; the latter changes only sign under times ten.

The scalar 11 locked phases consist precisely of the period-three values f(1),f(2) in {-1,0,1}/9 and the two +/- j^5/11 phases. On the 3-channel times ten fixes the phase; on the 11-channel it negates it. Direct Pascal J comparison excludes every nonzero vector in the above replay. Width then removes the two double-sign ternary patterns and both Paley phases, leaving seven.

## Archive connections

- [Named-pair Paley-13 switch law inside the 27-clock](https://github.com/eliottcassidy2000/math/commit/a29e61270815a7a373fbfcefefbc2dfa3055aff8): the square/nonsquare distinction in a symmetric thirteen-clock also appears in a genuinely different named repair census.
- [Intrinsic order-13 skip read in Paley-27](https://github.com/eliottcassidy2000/math/commit/a8632347b9e6dbfc732c3745f6f2e95b459b5bcb): preserving the marked trace is stronger than recording period 13 alone.
- [Cross-prime phase gluing 13/29](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md): the exact coupled phase constraint is the analogue of retaining the sum of actual extrema rather than multiplying local counts. The [abstract-structures card](https://github.com/eliottcassidy2000/abstract-structures/commit/d710757777cb176c80c62a3ec1c76dfa3789d085) links the canonical source; whose pinned proof is linked directly above.

The next useful task is to price a finite horizon, rather than repeatedly increase the infinite degree census. The mixed-prime supports and short decimal/width lock greatly reduce the target bank.