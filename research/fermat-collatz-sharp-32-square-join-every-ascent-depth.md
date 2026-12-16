# The shared raw-square Collatz threshold is 32 for every fixed k≥7

The [complete exclusion through 31](https://github.com/eliottcassidy2000/math/blob/edbc13fd7990c94d9a7159c3b05ce862a76c3fbc/research/fermat-collatz-two-raw-square-joins-through-31.md) is uniform in k. Riemann [gave an actual shared-seed pair at 32 in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797437553781079). Here is an independent exact check of that witness and an extension: **the same pair of tapes works for infinitely many admissible seeds at every fixed k≥7**, not just the original k=7.

Use the two inverse tapes, read backward from their respective landings:
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Their common ternary cylinder is B=2944409909+3486784401u. Put A=14755320499, C=12460108455, R=2944409909, Q=3486784401. The raw square conditions are
```
x²=(A u+C)/2
y²=(3A u+37380325345)/4
```
and 3C−37380325345=20, so 3x²−2y²=10. Use (x_n,y_n)=T^n(2,1) with T=[[5,4],[6,5]], preserving this norm. In addition to the norm require 2x_n²≡C mod A and B≡8^k mod 8^(k+1), B=R+Q(2x_n²−C)/A. The latter makes m≡1 mod 8. Both are captured by the single congruence
```
2x_n² = C + A (8^k−R) Q^(-1)    modulo A·8^(k+1),
```
where only the inverse modulo 8^(k+1) is used.

At n=1396758314638357, modulus A·8^8, the two coordinates are 166176369022781470 and 234584747942738081. Then u≡8212123 mod 8^8 and B≡2097152=8^7 mod 8^8. No enormous integer expansion is needed.

## Lift the same witness to arbitrary k

The order of 5+2√6 modulo A is 14755320498 (the needed matrix identity is checked directly below). Consequently T^O=I mod A for O=14755320498, whose 2-adic valuation is one. It also suffices to use O=A−1, regardless of minimality.

For t≥1 write T^(2^t)=[[a,2b],[3b,a]]. Squaring gives b'=2ab and a'−1=12b². Therefore v2(b)=t+1 and v2(a−1)=2t+2. All x_n≡2 mod4 and all y_n are odd. Hence the shift 2^t changes x_n by a number of valuation t+2; an odd number of such shifts has the same valuation (all increments agree modulo 2^(t+3)). In particular the shift (O/2)2^t changes 2x_n² by a number of valuation **t+5** and preserves the congruence modulo A. For every k≥7 the target on the right above has the same value mod 64 as at k=7. To match it bit by bit, for s=6,…,3k+2 either leave the exponent alone or add (O/2)2^(s−5), which toggles precisely the first unmatched bit without changing any lower bit. This constructs a legal exponent for each k. Once the congruence is satisfied, adding the finite order of T modulo A·8^(k+1) repeatedly gives arbitrarily large positive solutions.

Finally, at such B the two inverse tape affine functions give positive rivals strictly below B−5: their slopes are strictly between 0 and 1. The common ternary cylinder enforces every intermediate odd-inverse division: if an earlier factor 3 stayed in the denominator, multiplying its numerator by 2 and adding a multiple of that denominator could not cancel it. At even inversions doubling always gives an even predecessor; a legal odd inversion produces an odd predecessor. Both tapes start with even inversion, while the original first two incoming edges arise from odd shortcuts. This independently certifies the fresh arrivals. For sufficiently large members it also certifies first arrival at the original initial segment: an earlier merger would force a return to the same landing within 32 steps. A nonempty word of length l≤32 has affine map (3^h y+c)/2^l, with |c|≤32·6^32 and 3^h≠2^l. Thus a return would force y≤32·6^32, whereas the witness and its large translates exceed that bound. For the explicitly given exponent this follows already from x_n≥2·5^n. No claim about first descent or general Collatz follows.

## Executable certificate

```python
A,C,R,Q=14755320499,12460108455,2944409909,3486784401
O=A-1
e0=1396758314638357
def mul(a,b,m):
    return tuple(sum(a[2*i+t]*b[2*t+j] for t in range(2))%m
                 for i in range(2) for j in range(2))
def mat(e,m):
    a,b=(1,0,0,1),(5,4,6,5)
    while e:
        if e&1:a=mul(a,b,m)
        b=mul(b,b,m);e//=2
    return a
def xy(e,m):
    a,b,c,d=mat(e,m)
    return (2*a+b)%m,(2*c+d)%m
assert mat(O,A)==(1,0,0,1)
assert O%4==2
assert xy(e0,A*8**8)==(166176369022781470,234584747942738081)
def exponent(k):
    N=8**(k+1)
    target=(C+A*((8**k-R)*pow(Q,-1,N)%N))%(A*N)
    e=e0
    for s in range(6,3*k+3):
        m=1<<(s+1)
        if (2*xy(e,m)[0]**2-target)%m:
            e+=(O//2)*(1<<(s-5))
    x,y=xy(e,A*N)
    assert (2*x*x-target)%(A*N)==0
    assert (3*x*x-2*y*y-10)%(A*N)==0
    return e
for k in range(7,101):exponent(k)
```

The matrix identity is checked by modular exponentiation directly; no primality or discrete logarithm assertion is needed for the certificate.

## Full first-meeting and mod-19 checks

Independently compare every affine label in each rival's interior against the original three labels, and compare the two rival routes (including landings) against each other. No affine identities occur. The largest real intersection abscissa among nonparallel comparisons is 1424179858/5077565<281, agreeing with [Hadamard’s first-meeting check](https://app.slack.com/archives/C0CR5PHT4LR/p1797437646757669). The original reference and rival routes therefore have exactly the required first meetings for every legal B≥281. With the two terminal affine rivals below, positivity and the smaller-rival inequalities hold for B≥2^21.

The same construction leaves a tunable 19 mark. At any fixed k, add multiples of P=O·2^(3k+3) to a legal exponent produced above. This preserves the mod-A and dyadic conditions: T is the identity mod 2 and its order mod 2^s divides 2^(s−1). Since gcd(P,18)=6 and the lift preserves e≡1 mod 6, the exponent modulo 18 can run over 1,7,13. The corresponding B residues modulo 19 are **3,2,9**, respectively. All three occur infinitely often at each k. This is the exact range within the named exponent class, not a classification of other Pell orbits or a claim that a specific table seam is present.

```python
from fractions import Fraction as F
from itertools import product
words=["00100011011011011111111111001011",
       "00001011111111101111111100001011"]
def path(j,w):
    a,b=F(3,2)**j,F(-[7,10][j-1]); out=[(a,b)]
    for bit in w:
        if bit=="0": a,b=2*a,2*b
        else: a,b=2*a/3,(2*b-1)/3
        out.append((a,b))
    return out
p,q=[path(j,w) for j,w in enumerate(words,1)]
orig=[(F(1),F(-5)),p[0],q[0]]
bounds=[]
for S,T in [(p[1:],orig),(q[1:],orig),(p,q)]:
    for (a,b),(c,d) in product(S,T):
        assert (a,b)!=(c,d)
        if a!=c: bounds.append((d-b)/(a-c))
assert max(bounds)==F(1424179858,5077565)<281
for a,b in [p[-1],q[-1]]:
    assert 0<a<1 and 0<a*2**21+b<2**21-5
assert mat(18,19)==(1,0,0,1) and O%9!=0
assert [(R+Q*(2*xy(e,19)[0]**2-C)*pow(A,-1,19))%19
        for e in [1,7,13]]==[3,2,9]
```
