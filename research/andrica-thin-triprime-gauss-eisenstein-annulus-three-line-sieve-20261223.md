# The thin actual triprime carrier is a sievable Gauss/Eisenstein annulus

The following gives an absolute bound, independent of the number of supplied prime labels, on all actual squarefree triprimes whose three primes occupy one thin cube-root collar. It merges the Gauss chord wedge, exact additive carry, and a three-line prime wheel.

**Theorem.** Let P grow, H<=2 sqrt(P)+1, r=P^(1/3), B=P^(1/6)=sqrt(r). Fix any interval of factor labels of width D<=B/10. Then the number of distinct products q1 q2 q3 in (P,P+H] of primes all in this same collar is O(B/(log B)^3), uniformly over its location. A fortiori any squarefree rough triprime incidence hypergraph in the collar has this total edge bound. We do not assume equidistribution of prime labels or fullness of any rank layer.

## 1. One sum and one quadratic annulus

If some such triple exists, the collar lies within D+O(1) of r. Expand products about its least integer label T. The variable leading coefficient T^2(sum offsets) changes by at least 2T^2 for different sums of odd primes. All lower term differences are at most 3TD^2+D^3, so the product interval locks the additive sum S=q1+q2+q3, as in [residue Young boards](andrica-actual-thin-carrier-residue-young-board-capacity-20261223.md).

Set t=S/3, x=q1-t, y=q2-t, z=q3-t=-x-y. Directly,
  q1 q2 q3 = t^3 - t (x^2+xy+y^2) + xyz.
Here |x|,|y|,|z|<=D, t~r. Thus the actual pair (q1,q2) lies in a translated ellipse annulus A for Q(x,y)=x^2+xy+y^2 with squared radii bounded above by 3D^2 and difference at most (H+2D^3)/t=O(B). Intersect that range with [0,3D^2]. Its area is O(B) (ellipse area at Q<=u is 2pi u/sqrt(3)); its outer radius is O(B). The collar box can be discarded for an upper bound. This is the genuine hexagonal/triangular lattice behind the cubic root chart.

## 2. Uniform lattice error for every named residue class

For an ellipse disk of radius L of this fixed shape and arbitrary translated lattice u+dZ^2, the count is its area/d^2+O((L/d)^(2/3)+1), uniformly. Here is the standard smoothing proof to keep the needed uniformity explicit.

Scale to d=1. For L>=1 sandwich the disk indicator by convolving disks with radii L±C delta with a smooth nonnegative mass-one bump supported in a disk of radius delta=L^(-1/3), using the equivalent Euclidean norm. The difference in areas is O(L delta). Under a fixed linear transform of the circle, divergence theorem reduces the Fourier transform to a boundary integral with factor O(L/|xi|). The angular oscillatory integral is O((L|xi|)^(-1/2)): split intervals of size (L|xi|)^(-1/2) at the two stationary directions and integrate by parts elsewhere. Thus nonzero Fourier coefficients are O(L^(1/2)|xi|^(-3/2)). The bump contributes (1+delta|xi|)^(-3); Poisson summation and the two-dimensional annular sum give O(L^(1/2)delta^(-1/2)). Both errors are O(L^(2/3)). Translation only multiplies Fourier coefficients by unit phases. For L<1 both area and counts are O(1). Subtract the two ellipse disks to obtain the same uniform O((B/d)^(2/3)+1) for the annulus, regardless of whether one is empty.

## 3. Three forbidden lines per prime

For odd prime p the bad residues are q1=0, q2=0 or S-q1-q2=0 mod p. The union comprises
  g(p)=3p-3+1[p divides S]
points in (Z/p)^2, by inclusion-exclusion. For squarefree odd d, bad-at-every-p|d residue pairs number g(d)=product g(p). Put f(d)=g(d)/d^2. If N_d counts these bad-at-every-factor points in A, the preceding lattice estimate gives
  N_d=area(A) f(d)+O(g(d)((B/d)^(2/3)+1)).
Uniformly g(d)<=3^omega(d)d=d^(1+o(1)). Notice the arithmetic dependence on S is kept on the actual translated annulus: the three lines concur iff p divides S.

## 4. Self-contained upper-bound sieve

Choose R=B^(1/16). All actual prime factors are much larger than R. For squarefree odd d<=R use real weights lambda_d with lambda_1=1 and zero otherwise. If all three integer coordinates q1,q2,S-q1-q2 have no prime divisor <=R, its contribution to (sum_{d jointly bad} lambda_d)^2 is exactly 1. All other contributions are nonnegative. Sum over the annulus to bound surviving ordered pairs by
  area(A) sum_(d,e<=R) lambda_d lambda_e f(lcm(d,e))
  + O(sum_(d,e<=R) |lambda_d lambda_e| g(lcm(d,e))((B/lcm(d,e))^(2/3)+1)).

For completeness, diagonalize the quadratic form. Set h(p)=f(p)/(1-f(p)) and extend multiplicatively to squarefree d. For y_l=sum_{d:l|d}lambda_d f(d), the form is sum_l y_l^2/h(l), since 1/f(gcd(d,e))=sum_{l|d,e}1/h(l). Also sum_l mu(l)y_l=lambda_1=1 by Möbius inversion. With G=sum_(l<=R, odd squarefree) h(l), optimum y_l=mu(l)h(l)/G gives value 1/G. Inverting,
  lambda_d=mu(d)h(d)/(G f(d)) sum_(k<=R/d,(k,d)=1,odd squarefree)h(k).
It has lambda_1=1 and |lambda_d|<=1: the denominator G contains all products e k with e|d and k in this last sum, whose total weight equals (h(d)/f(d)) sum h(k). This verifies the required weights rather than assuming a black-box sieve estimate.

For p>=3, h(p)>=3/p uniformly in S. Hence G>>log^3 R: restrict to squarefree products of odd primes <=Y=R^a with small fixed a>0, weighted by 3^omega(d)/d. Total unrestricted mass product(1+3/p)>>log^3 Y (compare with the cube of the harmonic Euler product, correction convergent). The weighted expectation of log d is <=3 sum_{p<=Y}log p/p=O(log Y), by the elementary Chebyshev bound and partial summation. Choose a sufficiently small so Markov leaves at least half this mass with d<=R. This proves the lower bound without using any distribution of the actual primes.

The total lattice error with |lambda_d|<=1 and lcm<=R^2 is
  O(B^(2/3) R^(8/3+o(1))+R^(4+o(1))) = O(B^(5/6+o(1))).
Main term is O(B/log^3 B), dominating this error. Each actual product contributes at least one surviving ordered pair; if distinct, precisely six. The asserted bound follows.

## 5. Meaning and next step

This improves the purely combinatorial v^2/8 ambient bound for dense collars (and the mod-3 v^2/10 refinement) to an absolute Gauss annulus times a three-dimensional sieve penalty. In particular it is negligible compared with sqrt(P)/log P, the scale of the entire short interval's expected prime or rough-site stock. It does not imply that the entire stock comes from one collar, or prove a lower bound on primes. The promising next extension is to rational leading scales k_i r: lock the weighted offset sum and then sieve the corresponding positive definite quadratic ellipse in its actual common lattice, comparing the number of necessary charts to the total rough-site capacity.

Exact checks: all 279 centers mod odd primes 3 through 43 gave the three-line g(p) count; 107604 integer triples passed the product identity exactly.

Archive roots:
- [Chorded Gauss wedge](gauss-circle-chord-wedge-chan-pak-switching.md): one physical chord and quadratic staircase.
- [Prime residue Young boards](andrica-actual-thin-carrier-residue-young-board-capacity-20261223.md): sum lock and real mod-3 receiver geometry.
- [Dyadic divisor chain marked lift](half-unit-inversion-dyadic-chain-divisor-histogram-20261223.md): each residue chart must retain its actual lattice rather than only a scalar histogram.
- [Weil rational-scale kernel](https://github.com/eliottcassidy2000/math/commit/3ba772133fb060d26162b093105c3da1801f58bd): framework for moving the ellipse to other factor-ratio charts.
