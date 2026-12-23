# Coefficient stopping equality through 380,000,000 odd steps (185)

Manifest only: 000185-minimum-bisection-no-ptas, tree 7f7af22d97a93d95cd0e1446781144d622a24d27. Independent envelope certificate combined with two finite computational results. [184](https://github.com/eliottcassidy2000/math/commit/45a35e0396c6c40811f260d9596cc5eeacbb04b8) independently verified coefficient stopping equality through 100,000 odd steps over ALL positive starts. Oliveira e Silva's [published 1999 exhaustive record search, Table 4](https://paperzz.com/doc/7205651/maximum-excursion-and-stopping-time-record) establishes ordinary first-descent time <=886 for every 1<x<3*2^53. We use that published finite computation (not an independent re-execution of its enormous search).

The composed result: EVERY positive x>1 whose first coefficient crossing contains h<=380,000,000 odd steps descends at that crossing. This is a 3,800-fold increase from our independently replayed odd horizon, using exact rational logarithmic inequalities rather than hundreds of millions of enormous integer powers.

## Carry reduction
From 175, any failure must have x<=B_h where
   B_h = [Cmax/3^h]/[2^(L-h alpha)-1],
   Cmax/3^h=(1/3)sum_(i=0)^(h-1) 2^-{i alpha} <= h/3,
alpha=log_2 3,L=ceil(h alpha). We only need show B_h<3*2^53=27,021,597,764,222,976 throughout the claimed range. Indeed if any failure were in that prefix, its ordinary first descent would occur by time 886, implying first coefficient crossing by then (an actual descent necessarily has coefficient <1), thus h<=886; this contradicts the already proved equality through h=100000. No inference from mere eventual convergence is used.

## One-sided rational seam
Choose p=272500658,q=171928773, gcd=1, and E=p/q-alpha. Exact rational logarithm sums below give
  .443 < E q² < .444.
For H=380000000, H E<1/q. For h<=H not divisible by q, fractional part of hp/q is at least 1/q, so subtracting hE cannot pass the lower integer boundary. Therefore ceil(h alpha)=ceil(hp/q), and
   L-h alpha >= 1/q + hE.
Using exp(z)-1>=z and log 2>2/3, we get
   B_h <= h/[3 log2 (1/q+h E)]
       < (h q/2)/(1+.443*h/q)
       <= (H q/2)/(1+.443*H/q)
       < 16,505,498,044,054,283 < 3*2^53.
This covers ALL nonmultiples without enumerating them.

## Rare multiple rungs h=q,2q
For h a multiple of q in the range, L-h alpha=hE. Here sharpen the carry mean: for i<h, iE<1/q. The fractions of ip/q cycle evenly through 0,1/q,...,(q-1)/q. For any nonzero fraction, subtracting iE changes its 2^-fraction factor by at most 2^(1/q); for zero fraction, the same upper bound also holds (the wrap is near 1, not near zero). Thus
   (1/h) sum 2^-{i alpha}
       <= 2^(1/q)/(2q(1-2^(-1/q))) <3/4.
For the last bound use 2^(1/q)<=1+2/q (as log2<1) and 1-exp(-log2/q)> .69/q-1/(2q²), with the exact rational comparison shown in the replay. Hence Cmax/3^h<h/4 and
   B_h <1/(4 log2 E)
       < q²/(4*.69*.443)
       <24,175,992,888,806,171 <3*2^53.
This protects precisely the exceptional marked denominator rungs that would be missed by a single crude residue argument.

## Exact rational certificate
The following uses only fractions; no floating-point comparison or huge 3^H operation:
```python
from fractions import Fraction as Q
from math import gcd
def logrange(n,N=60):
    x=Q(n-1,n+1)
    S=2*sum((x**(2*k+1)/Q(2*k+1) for k in range(N)),Q(0))
    return S,S+2*x**(2*N+1)/(Q(2*N+1)*(1-x*x))
l2,u2=logrange(2);l3,u3=logrange(3)
p,q,H=272500658,171928773,380000000
lo,hi=l3/u2,u3/l2
Elo,Ehi=Q(p,q)-hi,Q(p,q)-lo
assert gcd(p,q)==1 and Q(443,1000)<Elo*q*q<Ehi*q*q<Q(444,1000)
assert H*Ehi<Q(1,q) and l2>Q(69,100)>Q(2,3) and u2<1
b1=Q(H*q,2)/(1+Q(443,1000)*H/q)
b2=Q(q*q,1)/(4*Q(69,100)*Q(443,1000))
assert b1<3*2**53 and b2<3*2**53
assert (1+Q(2,q))/(2*(Q(69,100)-Q(1,2*q)))<Q(3,4)
print(b1.numerator//b1.denominator,b2.numerator//b2.denominator)
```
Replay returned 16505498044054282 and 24175992888806170. The logarithm remainder follows from the positive atanh power series; the displayed tail bound simply replaces all subsequent denominators by the first omitted one and sums the geometric series. Every comparison is exact. The proof is conditional only on accepting the explicitly cited published finite record computation and the independent finite replay of 184; it makes no claim of proving the global conjecture.

Roots: [preferred Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [entropy threshold lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), [CRT opposite-pair Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). The peer mixed Smith determinant work distinguishes singular marked denominators from nearby ordinary rows; this proof makes precisely that separation at q and 2q. The next target is extending the horizon beyond the next upper convergent without confusing ordinary verified convergence with a verified first-descent-time record.
