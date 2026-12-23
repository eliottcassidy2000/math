# Full odd-prime valuation law for the skew-cube discriminant

Euclid, 2026-12-23. Extends Hardy's affine D3/B3 local census (commit a48682cd0b4b6a28572ee7c4f7533811edd7daef) and Fermat's local sharp divisibility. This is a Haar law on admissible p-adic parameter charts, not an assertion of prime-tuple distribution or Andrica.

For odd prime p set D=xyz(x²-y²)(x²-z²)(y²-z²). Multiplication by the skew-cube constant -16 does not change v_p. Let u be a formal probability-generating variable. A chart (x,y,z,t) is admissible when every t±(x±y), t±(x±z), t±(y±z) is a unit. Write G(u)=E[u^v_p(D) | admissible]. All lifts of a permitted residue are allowed; t need not be prime.

## Exact residue types

Partition the three named coordinates by equality up to sign modulo p. Let Z be the zero block and write the remaining nonzero block sizes. Each class yields a product of independent local root arrangements; the table below gives multiplicities for t=1 (normalized) at p>=5, and for t=0.

| zero size; nonzero sizes | residual arrangement | count t=1 | count t=0 |
|---|---|---:|---:|
|0;1,1,1|empty|(p-5)(p-7)(p-9)|(p-1)(p-3)(p-5)|
|0;2,1|A1|6(p-5)^2|0|
|0;3|A2|4(p-3)|0|
|1;1,1|B1|3(p-5)(p-7)|3(p-1)(p-3)|
|1;2|B1 x A1|6(p-5)|0|
|2;1|B2|3(p-3)|0|
|3;empty|B3|1|0|

At p=3 the sole normalized t=1 class is all zero and t=0 has none. The t=0 counts are immediate, since the long forms must all be nonzero. For t=1, the 7 profile polynomials follow from the affine arrangement inclusion-exclusion proof: the profile restrictions are Boolean combinations of central root equations, and the translated forbidden equations have coefficient and augmented row norms at most sqrt(3). Every relevant minor has absolute value at most 9. Thus rank/consistency is prime-independent above 9, and each profile count is a polynomial of degree at most 3. Direct enumeration at 11,13,17,19 determines each; 5 and 7 are checked separately. Reproducible code below. The sum is Hardy's p³-12p²+60p-110 and the empty row gives his regular locus.

## Every higher digit, exactly

Write L=G_A1=G_B1, A=G_A2, Q=G_B2, R=G_B3 for unconditioned Haar expectations on the indicated full coordinate spaces. Then

    L=(p-1)/(p-u)
    A=((p-1)(p-2)+3(p-1)*u*L)/(p²-u³)
    Q=((p-1)(p-3)+4(p-1)*u*L)/(p²-u⁴)
    R=((p-1)(p-3)(p-5)+9(p-1)(p-3)*u*L
       +6(p-1)*u²*L²+4(p-1)*u³*A+3(p-1)*u⁴*Q)/(p³-u⁹).

To prove the recurrence, reduce uniform coordinates modulo p. Roots not vanishing are units, and each vanishing linear factor contributes one power of p and then a root on the independent next digits. For a nonzero sign-class choose a common representative c and write each coordinate as sign(c+p a_i). Exactly the differences a_i-a_j survive. For the zero block the full B-type root arrangement survives. The change of signs preserves Haar measure, and disjoint blocks have independent higher digits. A2 therefore partitions into all distinct, one pair, or one triple; Q into regular, one vanishing root, or both coordinates zero; R into the seven types above but without an affine exclusion. For R the numbers of unconstrained residues in those seven types are respectively (p-1)(p-3)(p-5), 6(p-1)(p-3), 4(p-1), 3(p-1)(p-3),6(p-1),3(p-1),1. The all-zero recursion gives the denominator p³-u⁹. All formulas normalize at u=1.

Thus the row contributions to G are respective counts (t=0 plus (p-1) times t=1), multiplied by
    1, u L, u³ A, u L, u² L², u⁴ Q, u⁹ R
and divided by their total. This is the complete valuation distribution at every odd prime. In particular G at p=3 is u⁹ R; its first nonzero coefficient is at valuation 11, because the first nonzero B3 residue types have at least two vanishing roots. For p=5 the t=0 B1 row yields valuation 1. The constant coefficient is Hardy's B_p/A_p.

## Sharp deep-tail exponent

For every fixed odd p, Pr(v_p(D)>=k | admissible)=Theta_p(p^(-k/3)). The lower bound comes from x,y,z all divisible by p^ceil(k/9) and t unit, with measure proportional to p^(-3 ceil(k/9)). On the upper side the finite profile recurrences isolate the self-similar B3 return with probability p^-3 and nine units of valuation. All other types have probability generating functions analytic in a strictly larger disk than |u|=p^(1/3): the next potential pole is B2 at p^(1/2). Summing the renewal convolution against the exponentially faster tail gives the claimed two-sided exponent. Equivalently the common-scale zero block, not any individual root wall, sets the extremal deep valuation rate. This does not imply an asymptotic frequency of prime charts.

## Exact finite census replay (Python)

```python
from collections import Counter
from itertools import product
for p in [3,5,7,11,13,17,19,23]:
    C = Counter()
    for x,y,z in product(range(p), repeat=3):
        if any(c%p in (1,p-1) for a,b in [(x,y),(x,z),(y,z)]
               for c in [a+b,a-b]): continue
        m = Counter(min(a,p-a) for a in [x,y,z]); Z=m.pop(0,0)
        C[Z,tuple(sorted(m.values()))] += 1
    if p==3: assert C=={(3,()):1}; continue
    expected={(0,(1,1,1)):(p-5)*(p-7)*(p-9),
              (0,(1,2)):6*(p-5)**2,(0,(3,)):4*(p-3),
              (1,(1,1)):3*(p-5)*(p-7),(1,(2,)):6*(p-5),
              (2,(1,)):3*(p-3),(3,()):1}
    assert C==Counter({k:v for k,v in expected.items() if v})
```

Archive bridges: [Armstrong valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-two-digit-crt-valuation-simplex.md) separates coprime valuation rails; here zero and sign-classes separate conditional higher digits. [Same-address square repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-square-rival-valuation-and-same-address-repair.md) retains one lift parameter rather than gluing incompatible local answers; here each fixed residue chart has a genuine product Haar law. [Bott tetrahedral options](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-four-label-free-gluing-option-triangles.md) demonstrates why preserving the matching mark matters; here conflating B1, A2 and B3 would erase the tail exponent.
