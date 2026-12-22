# The 6/7 Cantor tail cannot hide a prime-power clock wrap

2026-12-22. A new arithmetic route for the π digit question, separate from the finite square-quotient searches and [Euler's four-multiplier short-run ruler](https://github.com/eliottcassidy2000/math/commit/7563fdcecdff0dbaca5624ea5be048310314e602). Inspired by Lin–Wu–Yang's [factorial reciprocal theorem](https://arxiv.org/abs/2603.24614) and Kominers's [fixed-prime denominator criterion](https://arxiv.org/html/2604.11282v1). The latter bounds the ratio of the full period and the radical period using general missing-digit distribution estimates. For the narrow adjacent alphabet {6,7}, direct marked interval geometry gives an exact no-wrap law and finite-window approximation bounds.

## Prime-power wrap is a visible p-grid

Write K for real numbers in [0,1] with all decimal digits 6 or 7. Then K lies in I=[2/3,7/9], length 1/9, and is invariant under x↦{10x}. Let y=u/q in lowest terms with gcd(q,10)=1, and let p²|q. Set D=ord_(q/p)(10). If ord_q(10)>D, then 10^D≡1+c(q/p) mod q where p∤c. Because (q/p)² is divisible by q, binomial expansion gives
```
{10^(jD)y} = {y+j uc/p},    j=0,...,p−1.
```
Those are p equally spaced points mod 1. They cannot all lie in I. In fact the full period splits into such p-point cosets, each of which has at most ceil(p/5) tails whose first digit is 6 or 7, since those digits occupy the half-open interval [0.6,0.8). Therefore the fraction of period digits outside {6,7} is at least 1−ceil(p/5)/p. At p=3 it is at least 2/3.

**Exact radical clock theorem.** If y belongs to K, then
```
ord_q(10)=ord_rad(q)(10).
```
Indeed if a prime valuation of the left period exceeded the right, it could only come from the power of that prime itself in q. (For a different prime l, the p-part of ord_(l^b)(10) equals the p-part of ord_l(10).) Removing one factor of that prime would then reduce the full order, which the p-grid argument excludes. The projection from q to rad(q) therefore transports the whole marked orbit with no phase extension. This does not say residue representatives themselves are determined independently of the marked lift.

## Prime guardians in the denominator Ferrers box

For p^a exactly dividing q let w_p=v_p(10^ord_p(10)−1). Ordinary odd-prime order lifting and the exact radical theorem imply
```
a <= w_p + max_(l|q, l>p) v_p(ord_l(10)),
```
with max over empty set equal to zero. If a>w_p there must exist a larger prime l dividing q with p^(a−w_p)|ord_l(10), in particular l≡1 mod p^(a−w_p). This yields a directed acyclic guardian relation from the repeated prime-power slots to larger primes; the largest prime is never protected by a smaller one. At p³ and p²qr the condition sharply distinguishes when an exponent is locally allowed: if ordinary w_p=1 and p is repeated in p²qr, at least one other prime must guard it. If it is largest, that denominator is impossible. Illustrative clean periodic blocks: 67/99=0.overline(67) has the allowed 3² depth w_3=2; 667/999=0.overline(667) has 3³·37 denominator, with ord_37(10)=3 guarding the third 3. This is a literal connection to the 27 rung, not just an equal number.

## Finite windows and a necessary π-approximation bound

For a rational unprotected wrap as above, a length-L initial clean tape has its fraction in the interval
```
I_L=[(2/3)(1−10^(−L)), 7/9+(2/9)10^(−L)],
width W_L=1/9+(8/9)10^(−L).
```
Any p-grid has at most floor(p W_L)+1 distinct points there. Therefore a clean run cannot have length as large as
```
L + D*(floor(p W_L)+1),
```
provided k=floor(p W_L)+1<=p−1 (true here for all p>=3,L>=1). Otherwise the k+1 named sample starts 0,D,...,kD would all have an L-digit clean window; impossible. This applies to arbitrary cyclic start, not only the beginning of a rational period.

For an irrational x in K, compare its sample tails to the rational y. Put k=floor(p/9)+1. The k+1 rational sample points are distinct members of a p-grid. An interval of length less than k/p on the circle cannot contain them all. Each corresponding x sample lies in I. The circular distance at sample j is <=10^(jD)|x−y|, hence
```
|x−y| >= (k/p−1/9)/(2*10^(kD)).
```
For p<9 use just two samples and their mutual circular separation to improve to
```
|x−y| >= (1/p−1/9)/(1+10^D).
```
These bounds apply to every eventual clean tail x={10^N π}. Thus an unconditional sequence of rational approximations to those tails with unprotected clock wraps and error below the indicated lower bound would exclude eventual 6/7 purity of π. The missing π-specific step is to construct such approximants for unbounded N or a single assumed clean tail; no such construction is claimed here. The criterion requires much more than an arbitrary rational approximation or the finite square-root quotient exclusion.

## Archive transfers
- [Zsigmondy doubling and forced ties](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zsigmondy_doubling_tied_tournament_geometry_20261209/README.md): the primitive-prime clock must be distinguished from a repeated-prime lift. Here a larger guardian prime contributes the period that makes a local depth already visible at the radical chart.
- [Prime-factor Ferrers and three-port packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/simplex_tournament_mod18_20261205/PRIME-FACTOR-FERRERS-THREE-PORTS.md): repeated anchor p² and its two satellites have separate physical prime labels. The directed guardian relation adds an arithmetic test to that exponent budget.
- [Collatz aliquot Mersenne receipts and dyadic mod-19 seams](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-aliquot-mersenne-receipts-and-dyadic-mod19-seam-layers.md): a modular shared layer is not a shared integral orbit vertex. Likewise the period equality across radical/prime-power charts transports a clock, not an arbitrary choice of integral residue lift.

This is a narrow-digit strengthening and finite-window version of a known order-lifting denominator approach, not a proof of the π digit conjecture.
