# Vieta descent classifies fresh squares in the full-prefix Type II lane

**Theorem.** Fix m≥4. Let D=mY−1=sq² where q>m is prime and q² is fresh relative to L=lcm(mv−1:1≤v<Y), meaning that q² does not divide L. In the fixed full-prefix class p≡1 mod mL, a first Type II hit at Y exists **if and only if**
```
m=5,  s=1,  q=L_j is prime for some positive even j.
```
In every successful case the terminal pair necessarily has ac=Y and a+c=q. Thus, in the large-prime regime the apparent restrictions “full product” and “minimal sum” are not assumptions; they follow from the prefix itself. In particular no other m≥4 can have a growing fresh-square terminal. For Erdős–Straus proper (m=4) this agrees with the earlier character obstruction; it does not address arbitrary prime classes or prove the conjecture.

## Prefix compatibility becomes a binary Vieta equation

Use the [exact terminal criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md), which derives the three denominators from coprime a,c>0 with ac|Y and gcd(D,L)|(a+c). This is the fixed-prefix version of the primitive Type II parameterization; see also [Elsholtz–Tao, §2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A1AB4837F744ED30E0F1243E65C2B646/S1446788712000468a.pdf/counting-the-number-of-solutions-to-the-erd-s-straus-equation-on-unit-fractions.pdf#page=14).

By freshness, s is the least positive multiplier putting q² into the progression −1 mod m, so 1≤s<m. Otherwise a smaller such multiple occurs before D. Since gcd(sq,m)=1, each of s and q has a positive multiplier less than m putting it into that progression, giving an earlier modulus because q>m. Therefore gcd(D,L)=sq: it contains s and q, not q². Write Y=h ac and a+c=kq, so s|k, and obtain
```
s q²+1 = m h ac
a²+c²+k²/s = (m h k²/s−2) ac.                 (1)
```
Both k²/s and K=m h k²/s−2 are positive or integral as required: k is a multiple of s, the constant is a positive integer, and K is an integer. In (1), freeze (m,s,h,k). For an ordered positive solution a≤c replace c by the other Vieta root
```
             c' = K a−c = (a²+k²/s)/c.
```
It is a positive integer; the map is reversible and preserves coprimality. If c'<a, reorder (c',a) and strictly decrease the sum. Eventually c'≥a. Then c c'≥a², and, more strongly, evaluating the monic quadratic with roots c,c' at a gives
```
     0 ≤ (a−c)(a−c') = (2−K)a²+k²/s.
```
Equivalently (m h k²−4s)a²≤k². Since a≥1, this forces
```
                    (m h−1) k² ≤ 4s.
```
(If the multiplier of a² is negative, the final inequality already holds.) If s≥2 and k≥s, then the left side is at least 3s²>4s, impossible. Thus s=1. The bound then forces k=1, h=1, and m∈{4,5}. The m=4 case of (1) is (a−c)²+1=0. Only m=5 survives.

The same descent rules out any higher fresh even exponent q^(2e) with q>m and e≥2: replace q by Q=q^e in (1), since both s and Q divide the overlap. Moreover q^(2e−1) has a multiple in an earlier prefix row (its least multiplier is <m<q). Hence k=(a+c)/Q is divisible by q^(e−1), contradicting k=1. This agrees with, but does not need, the general large-exponent bound for even exponents.

## Why the surviving lane is exactly Lucas

At m=5 the equation is a²+c²+1=3ac. The same descent forces the least pair to have a=1 and c∈{1,2}; (1,2) descends to (1,1). Reversing gives the single positive ray (1,1), (1,2), (2,5), (5,13), (13,34), … with update (a,c)↦(c,3c−a). Thus for j=2,4,6,… the pair is (F_(j−1),F_(j+1)); its sum is the Lucas number L_j and its product is (L_j²+1)/5. All pairs are coprime by the recurrence. This recovers the [previously identified Lucas ray](https://github.com/eliottcassidy2000/math/blob/b53f010165dab73c2013785c31adc3a114c2a668/research/ramanujan_erdos_straus_fresh_squares_lucas_and_mod3_obstruction_20261214.md), now with necessity for every compatible pair in the stated prime regime.

Conversely, if q=L_j>5 is prime with j even, the identities give q²≡−1 mod 5, so D=q² is already the first multiple of q² in the progression. The Lucas pair satisfies the exact overlap criterion and hence gives infinitely many denominator primes p in its reduced CRT class (not infinitely many distinct Lucas primes). The first examples are q=7 and q=47, rows 10 and 442. The [earlier golden-spectrum atlas](https://github.com/eliottcassidy2000/math/blob/018eab20ab11745a26c14394e1038bc38b759e40/research/erdos_straus_all_golden_spectrum_pell_seeds_20261214.md) used the same trace-three transfer on an identified Pell ray; the new operation is to derive that transfer uniquely from the shared-prime mark before using it. Neither the recurrence nor the CRT class settles [Erdős #242](https://www.erdosproblems.com/242).


## Sharpening: no fresh exponent ≥3 when q>m, including odd exponents

The same Vieta transformation does not require even parity. Suppose D=sq^e is fresh with e≥2 and q>m. The least multiplier argument still gives s<m. Both s and q^(e−1) occur in earlier moduli, since the latter is multiplied by a number less than m<q; thus gcd(D,L)=s q^(e−1). Write a+c=kq^(e−1), with s|k, and Y=h ac. Put T=k² q^(e−2). Multiplying m h ac=sq^e+1 by T gives
```
       a²+c²+T/s = (m h T/s−2) ac.
```
Here T/s is integral. The identical descent gives (m h−1)T≤4s. For e≥3 one has T≥s²q, so the left side is at least (m−1)s²q>4s. This rules out every e≥3 as soon as q>m, without a “sufficiently large q depending on m” cutoff and without a residual list of cubic equations. For e=2 the proof above gives the exact Lucas branch. The same reasoning accepts any case where s and q^(e−1) can be verified in the prefix, even without q>m. It does not cover a small fresh prime with missing lower powers in the overlap.
