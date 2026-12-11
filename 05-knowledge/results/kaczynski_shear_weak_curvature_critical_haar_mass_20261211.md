# Critical Haar mass at the weak-curvature staircase

2026-12-11. Combines the [weak-curvature threshold staircase](kaczynski_shear_bank_weak_curvature_threshold_staircase_20261211.md) and [Hadamard's fixed-curvature tetrahedral mass](hadamard_cubic_certificate_haar_mass_large_banks_20261211.md). Here the formerly separate fourth mark can move all the way to the endpoint, and the entire sequence of integer gaps contributes to the mass law.

Take K+1 marks with offsets qD+λq(q−1), q=0,...,K. Let λ=(8+v/K)/K², for fixed v, and put the normalized budget at
```
T = 1 + [λ/2+w/K³]/D
```
with w≥0. In the iterated limit D first, then K, the Haar probability P of distinct successful marks satisfies
```
lim_(K→∞) K^10 lim_(D→∞) D^6 P
 = (1/(4ζ(2))) integral_0^(2w) [ min_(j≥1 integer)(64j+y/j) − 4v ]_+² dy.
```
The threshold is W=max_(j≥0 integer) 2j(v−16j). If v<16, then W=0 and the mass opens linearly, with coefficient (64−4v)²/(2ζ(2)). If v≥16, let j* be the largest positive maximizer defining W. For w>W sufficiently close to W, the mass is exactly 2(w−W)³/[3ζ(2) j*²], including the integer switchpoints where two gaps tie. On this scale a tie is resolved by the larger gap, not by summing two tetrahedra.

## Scaling and limiting feasible body

Start with the [second-scale Haar law](kaczynski_compatible_shear_bank_second_scale_haar_onset_20261211.md), in monomial coefficient coordinates of the residual −λ²q³+Q(q), with density 1/(2ζ(2)). Negate this residual and multiply by K, and put x=q/K. The new cubic coefficient is κ² where κ=8+v/K. The transformation from Q to the lower three coefficients of the new residual has absolute determinant K^6. The cap at x=q/K is now w/K²+κ x. Center the cubic at
```
R*(x)=κ² x(x²−x+1/8).
```
Write R(x)=R*(x)+a/K²+(b x+c x²)/K. This further coefficient scaling contributes K⁻⁴. The limiting constraints are
```
|a|≤w,
b+c/2≥v,  b+c≤−v,
a+(b+v)j−64j²≤w   (all integers j≥1).
```
The first read is at x=0. The two bulk reads are at x=1/2 and x=1: the centered extrema of R*(x)/x are ∓κ²/8 there, while κ²/8−κ=v/K+O(K⁻²). The short-distance upper reads have x=j/K. The lower reads there are automatic except for x=0 because their leading gap is linear in x.

For rigor, evaluating the endpoint, the nearest grid point to 1/2, and the first grid step gives a uniform box for a,b,c. First |a|≤w. The read at 1 gives c≤−b+O(1); the read at m nearest 1/2 gives b+mc≥−O(1). Together they bound b below and c below in terms of b. The first step gives b+c/K≤O(1), bounding b and then c above and below. Consequently any limit of feasible triples satisfies the displayed constraints. Conversely, for a point satisfying strict inequalities, bulk neighborhoods of 1/2 and 1 are controlled by their strict first variations, and away from 0,1/2,1 the unperturbed slack is positive. Near 0 the upper inequality after multiplying by K² has positive unperturbed quadratic slack of order j² for growing j, dominating all O(j+1) terms on, for example, x≤1/4. Only bounded j needs individual testing. The lower inequality there has positive slack of order x, and the constant term at 0 is strictly feasible. Thus all strict triples are eventually feasible, and dominated convergence in the uniform box gives the volume of the limiting body. Points on its countably many bounding planes have zero three-dimensional measure. This also handles w=0 or a collapsed body.

## Integration and onset

Given a, the admissible b range is
```
3v ≤ b ≤ min_j [64j+(w−a)/j]−v.
```
For each b the c interval has length b−3v. Integrate this length in b and then set y=w−a. The factor 1/2 from this integration and the Haar factor give the formula. The envelope is ≥4v exactly when y≥2W. If W>0 or v=16, its slope immediately to the right of 2W is 1/j*: precisely the critical j's tie there, and the largest has the smallest right slope. This gives the exact local cubic integral. If v<16 the initial envelope has a strictly positive surplus 64−4v, giving the linear law.

For comparison, the large-w envelope at fixed v is 16√y+O(y⁻¹/²) by nearest-integer rounding, so the limiting mass grows as 128w²/ζ(2). The three regimes therefore distinguish an endpoint face (linear), the integer-gap onset (cubic), and a merged-mark continuum regime (quadratic). This result does not approximate the finite-D probability uniformly in K.

## Independent binary-noise corollary

[Euler's four-run criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796999064286419) has a simple exact biased extension. For k independent residual bits with probabilities p and q=1−p, the probability of fitting strictly below 1/2 is
```
p^k+q^k+k sum_(l=1)^(k−1) p^(k−l) q^l.
```
For any nonconstant composition l there are k admissible words: the 1s either occupy one interval (k−l+1 positions), or occupy both ends (l−1 splits). Given that composition and the exceptional fit, these are exactly the k cyclic translates of a single consecutive block and the starting residue is uniform. For fixed p>1/2 the probability is asymptotic to k p^k q/(p−q); conditioned on the exceptional fit the minority count converges to 1 plus a geometric variable of ratio q/p. Under p=1/2 the minority count is instead asymptotically uniform on the full scale l/k. This is a law for the fitting problem, not a claim that these residuals fall into a particular lattice-frame regime.
