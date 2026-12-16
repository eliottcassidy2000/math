# A sharp twelve-flip quintic in five fixed slabs

The [fixed-slab Vandermonde lock](https://github.com/eliottcassidy2000/math/blob/b3b69ab54a41550088094ed7ebdf104ab9a3a51b/research/littlewood-gilbreath-separated-repair-slabs-vandermonde-lock.md) limits the exponent of D in the first changed moment. Two additions: an explicit half-full design attains that exponent for every grade and every number of slabs, and at grade five a five-slab trade attains the quartic exponent with **exactly twelve flips**, two more than the tempting one-swap-per-slab budget.

## Five length-12 slabs: exact quintic payment

Take centers indexed by i=−2,−1,0,1,2 at spacing D, and give each slab the local integer slots −5,…,6. Translate all slots to nonnegative coordinates if desired. Write 'd' for a centered swap −d/2 → d/2, using the reverse when d<0. Use these swaps in the five slabs:
```
            (2), (−8), (2,10), (−8), (2).
```
Every slab can start and finish half full: include the removals, omit the additions, and fill its unused quota at untouched sites. All endpoints in each slab are distinct. This works at every integer D≥12.

Their local odd moments of order 1, 3, 5 are sums of d, d³/4, d⁵/16 respectively; even ones vanish. The first moments are 2(1,−4,6,−4,1), so their sums against i^ell vanish through ell=3. The third moments are 2(1,−64,126,−64,1), so their sums against 1 and i vanish. Thus joint grades 0–4 are unchanged. In ordinary powers the degree-five change is 240D⁴−2400D²+2160; as lower moments vanish, the binomial moment changes by
```
                     2 (D²−1)(D²−9).
```

### Why ten flips cannot do it at large spacing

For D sufficiently large, any competing selection's local power sums obey the coefficientwise lock. Apply it to the lower moments and to the degree-five polynomial minus the required payment, multiplied by 120. Uniformity holds even if the competitor depends on D: all local integer coefficients lie in fixed finite sets. In the displayed length-12 slabs, D>132000 is a sufficient explicit bound for all candidates with at most ten flips: coefficients are bounded by binom(k,j)·10·6^j·2^(k−j), k≤5, plus at most 2400 for the target. Reduction modulo D and division recursively give coefficientwise equality.

The five local first moments must be a nonzero multiple of (1,−4,6,−4,1): the first four Vandermonde equations force this vector and the grade-five D⁴ coefficient is nonzero. Therefore every slab needs at least two flips. With ten or fewer each must be a single swap. Call the nonzero signed length of that swap d_i and its local midpoint m_i. Its second moment change is 2m_i d_i. The three second-moment equations say sum_i i^ell m_i d_i=0 for ell=0,1,2. They have rank three and admit every affine midpoint vector m_i=a+bi, so those are all possibilities. The local third moment is 3m_i²d_i+d_i³/4. The first part sums to zero by affine linearity and the first-moment equations. The cube sum cannot vanish: 1³−4³+6³−4³+1³=90. This contradicts joint grade three. Each quota-preserving trade has even cost, so the first possible cost is twelve. Splitting the middle length 6 into lengths 1 and 5 preserves its first moment while changing the cube from 216 to 126, exactly the missing correction. The proof applies to any fixed finite widths for sufficiently large D, with a width-dependent threshold. It does not exclude cheaper moves at an isolated small D.

## Sharp exponent at every grade, with genuinely half-full slabs

Fix r≥2 and s≥2, and set q=min(s−1,r−1), t=r−q, W=2^(r+1). Take s length-W slabs with starts iD, i=0,…,s−1, D≥W. Start each one with the positive half of the ordinary Thue–Morse sign word (-1)^popcount(j), 0≤j<W. Its residual against half weights has generating polynomial (1/2) X^(iD) product_(h<r+1)(1−X^(2^h)), neutral through grade r.

For each q-bit number u, complement precisely the local block [2^t u,2^t(u+1)) in slab i=popcount(u). Different u give different physical blocks, and every complemented block has balanced signs since t≥1. The number of changed slots is 2^r. Remaining slabs, if any, stay unchanged. The residual polynomial of the new half-full selections relative to half weights, modulo (X−1)^(r+1), is exactly
```
 − product_(j<t)(1−X^(2^j)) product_(h<q)(1−X^(D+2^(t+h))).
```
Indeed the sign on a low block begins with (-1)^popcount(u); the high-bit subset both shifts its local offset and counts its slab. Group by the chosen high digits to factor the sum. It follows that the signed paid Newton moment is
```
           (−1)^(r+1) 2^(t(t−1)/2) product_(h<q)(D+2^(t+h)).
```
This attains D^q for fixed slab length as D grows. [Euler’s many-slab lever](https://github.com/eliottcassidy2000/math/blob/de49118d9080bbc8487ebb9be0095e18d7c547e8/research/gilbreath-many-slab-binomial-lever-distinct-sites.md) independently uses the same staggered-lag product to obtain a growing-width diameter; the full Thue–Morse background here keeps all lower absolute moments at the fractional center. It does not require the fractional optimizer to round, nor does it fill the gaps between these payments. The fixed equal-spacing and freely designed signs are essential to this construction as stated.

## Checks and scope

A BigInt replay checks 175 exact moment identities: the twelve-flip trade at seven spacings from 12 to 10^12, and every q<r for 2≤r≤7 in the half-full product construction. The comparison with the [two-slab minimum-support sequence](https://github.com/eliottcassidy2000/math/blob/99495b64d9e10a8d6dd72241e8c46097d0770702/research/gilbreath-separated-slab-exact-grade-five-six-seven-cost.md) is between different targets (30D versus a quartic in D), not an improvement at 30D. The [two-slab quintic resonance](https://github.com/eliottcassidy2000/math/blob/fbb6ec27b114f91383bf25e60613344d0dcdcae1/research/gilbreath-two-slab-quintic-resonance-quartic-cutoff.md) instead grows the width and need not hit the fractional center. [The Pascal section product](https://github.com/eliottcassidy2000/math/blob/997bcda54a450ef35a7138332c2daa17c0486a68/05-knowledge/results/gauss_pascal_chain_endpoint_section_product_20261212.md) suggests carrying the marked digit shifts through multiplication; our product is the signed translation analogue, without a nonintersection determinant. These are frozen distinct-slot results, not statements on actual consecutive primes or their signs.
