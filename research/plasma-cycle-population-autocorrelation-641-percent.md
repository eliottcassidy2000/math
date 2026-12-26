# A 6.41% high-odd population bound for sufficiently high genuine Collatz cycles

Combine the exact occupation eigenfunction from [infinite-sheet fugacity transfer](https://github.com/eliottcassidy2000/each-problem/commit/0698bd4567b60008f192be1cbc4ff634128e3003) with a new cyclic autocorrelation bound. The latter improves the window-selection loss: starts that are themselves high must already account for a definite share of all high occurrences. This gives:

**Theorem.** Every sufficiently large-minimum genuine positive shortcut Collatz cycle has strictly more than 6.41% of its distinct odd vertices at or above twice its minimum odd vertex. Excursion heights are unrestricted. This is an unconditional asymptotic shape restriction on hypothetical cycles, not their exclusion.

## Physical seed count with unlimited high-sheet excursions

Let W be a lower bound for an actual odd trajectory, and h=floor(log_3(W/(10 ln W))). A start is low if x∈[W,2W); its sheet coordinate is i_0=0. The corrected floor clock over h steps is one of h+1 mechanical vectors by the separated-wall argument, with its own buffered phase interval I. The total length of those intervals is O(1). See [physical phase charge](https://github.com/eliottcassidy2000/each-problem/commit/7e1cec9823c8c974a873d5561c3fa9cc79703e60) and [arbitrary-width transfer](https://github.com/eliottcassidy2000/math/commit/a38689e5fe50d1de1bbec6f224dde7f3ec2a9402).

With α=log_2 3, β=α−1, the increments d_j=1 or 2 and number b of twos is βh+O(1). In unrestricted sheets i≥0 a move to j is allowed iff j≤i+d_j−1. Let z∈(0,1/8), R=1/(1−z); fugacity z charges every positive destination. The exact identity
    1+z Σ_(j=1)^(i+d−1) R^j = R^(i+d−1)
shows that for any mechanical prefix starting at sheet zero, the sum of path fugacities times R^(end sheet) is R^(number of twos). In particular its fugacity sum restricted to a low endpoint is at most R^b.

A physical valuation word ending at sheet i_h has E_h=B_h+i_0−i_h=B_h−i_h, so its residue modulus can lose a factor 2^i_h. Split its final positive run of length k (k=0 allowed for ending low). Its positive sheets start at 1 and grow by at most one per step; their shapes are bounded by the kth Catalan number C_k, and i_h≤k. The prefix ending low has weighted sum ≤R^b. Summing over final-run lengths rather than charging each possible start separately gives
    Σ_(all histories) z^(# high destinations) 2^(i_h) ≤ R^b Σ_(k≥0) C_k (2z)^k = R^b Cat(2z),
a finite constant times R^b. This is an upper bound over paths, not a stochastic Collatz assumption.

If at most εh destinations are high, dropping the fugacity costs z^(−εh). Each valuation word fixes one residue modulo 2^(E_h+1), so its number of actual low starts in its own phase interval I is at most 1+C W|I|2^i_h/3^h. Including the unweighted part under the same endpoint factor and summing the h+1 base words gives physical seed bound
    O_z((h+W/3^h) exp(h[−β ln(1−z)−ε ln z])).
Thus the power exponent is s(ε,z)=[−β ln(1−z)−ε ln z]/ln3, with only a polylog factor. No upper height or final-low condition is required.

Take ε=83/1250=.0664 and z=51/500=.102. Rigorous rational log bounds below give s<.195257<1/5.117. The [published Bondareva–Luchin–Salikhov 2018 theorem 1](https://doi.org/10.22405/2226-8383-2018-19-1-15-25) states a lower bound of exponent 4.116201 for the nonzero integral linear form in ln2,ln3,1 at sufficiently large coefficient height. Using the safe exponent 4.117, the cycle identity
    0<E ln2−r ln3=Σ ln(1+1/(3x_i))≤r/(3W)
and E=O(r) imply r≫W^(1/5.117) for a genuine cycle of r distinct odd states of minimum W. Bounded r is also impossible for arbitrarily large W, by the same nonzero fixed linear forms. This is the established lower exponent used above, not a claimed finite effective onset.

## New window-selection inequality

Let x_i∈{0,1} mark the high states along the cyclic list of r odd vertices. Write δ=(Σx_i)/r. For lag s let C_s=Σ_i x_i x_(i+s) and at each start let H_i=Σ_(s=1)^h x_(i+s), using cyclic indices. Total high marks across starts is δrh. But high starts themselves contribute T=Σ_(s=1)^h C_s. Apply Cauchy–Schwarz to windows Y_i=Σ_(s=0)^h x_(i+s):
    r (h+1)^2 δ² ≤ Σ_i Y_i² = (h+1)rδ + 2 Σ_(s=1)^h (h+1−s) C_s
                                ≤ (h+1)rδ + 2h T.
Therefore T≥r[(h+1)^2 δ²−(h+1)δ]/(2h)=r h δ²/2−O(r). This gives the conditional low-start mean bound
    Σ_(i low) H_i ≤ rh(δ−δ²/2)+O(r).
Markov now shows the fraction of all starts that are low and have at most εh high destinations is at least
    1−δ−(δ−δ²/2)/ε−O(1/h).
This improves 1−δ−δ/ε without assuming independence, decorrelation, a limit of high-run lengths, or bounded excursion heights. The leading fraction is positive precisely for δ<1+ε−sqrt(1+ε²) (the relevant root). At ε=.0664 that root is .06419794...; for δ≤641/10000=.0641 the lower bound is at least .001478...−o(1). Since r≫W^(1/5.117), the positive fraction supplies too many distinct actual low starts compared with the upper power s<1/5.117, contradiction. This proves the stated 6.41% bound.

## Exact numerical certificate

Rational α upper bound 158497/100000 follows from 3^100000<2^158497; verify both bounds if desired. For log estimates use ln(p/q)=2 Σ_(j≥0) t^(2j+1)/(2j+1), t=(p−q)/(p+q), and bound the discarded tail by 2 t^(2J+1)/[(2J+1)(1−t²)]. Work at fixed denominator 10^12, rounding each contribution upwards for upper bounds (downwards for lower). The checked integers are upper ln(500/449)=107585210698/10^12, upper ln(500/51)=2282782465745/10^12, lower ln3=1098612288662/10^12. Hence upper entropy numerator 214510876429/10^12 and the strict comparison 5117·214510876429 < 1000·1098612288662. The good-window fraction is a positive rational without approximation.

```python
from fractions import Fraction as F
S=10**12
def ceil(a,b):return (a+b-1)//b
def lg(p,q,J,up):
 a,b=p-q,p+q;v=0
 for j in range(J):
  k=2*j+1;n=2*S*a**k;d=k*b**k
  v+=ceil(n,d) if up else n//d
 if up:
  k=2*J+1;v+=ceil(2*S*a**k*b*b,k*b**k*(b*b-a*a))
 return v
assert 2**158496<3**100000<2**158497
a,b,c=lg(500,449,20,True),lg(500,51,80,True),lg(3,1,30,False)
u=ceil(58497*a,100000)+ceil(83*b,1250)
assert (a,b,c,u)==(107585210698,2282782465745,1098612288662,214510876429)
assert 5117*u<1000*c
e,d=F(83,1250),F(641,10000)
assert 1-d-(d-d*d/2)/e>0
```

## Connections and limits

- [Whole high-run renewal](https://github.com/eliottcassidy2000/each-problem/commit/e3bfa09a1f9a16c4f74cdd40af43ee9debd67ec2) and [occupation eigenfunction](https://github.com/eliottcassidy2000/each-problem/commit/0698bd4567b60008f192be1cbc4ff634128e3003) provide the entropy input; the new gain is mainly cyclic autocorrelation rather than a more complex path transfer.
- [Phase interval charge](https://github.com/eliottcassidy2000/each-problem/commit/bb9277dab7932065bd43cf49e5be8efdea6d4338), [duration-free high correction](https://github.com/eliottcassidy2000/each-problem/commit/4b41f2f22f73bb876ed641fd93f55158a5e0260d), and [physical band geometric conjugation](https://github.com/eliottcassidy2000/math/commit/a38689e5fe50d1de1bbec6f224dde7f3ec2a9402) distinguish actual integer intervals from symbolic phase histories.
- [Coupled variance legs](https://github.com/eliottcassidy2000/math/commit/5b5c9fbb537e3aed3010463301c85296f61b7df5) and [cross-window additive energy](https://github.com/eliottcassidy2000/math/blob/bb64fde625fe43de8340607db5d0f6e067944c6d/research/gilbreath-fixed-window-shift-singular-series-energy.md) motivate using an overlap second moment instead of marginal occupation alone. No prime-gap estimate, ordinary Collatz convergence, or unrestricted cycle obstruction is inferred.
