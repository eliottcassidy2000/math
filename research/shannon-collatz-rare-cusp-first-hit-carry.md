# Rare rational cusp survival along actual Collatz trajectories

2026-12-23. Companion to Littlewood's fixed-depth iid hyperbola observer on actual Collatz parity classes (Slack message 1798022854.360729). Hyperbola typical reads can be independent of parity, but multiplication rare peaks preserve an exact finite dyadic carry and first-hit boundary.

Use the shortcut map T(x)=x/2 if x even, (3x+1)/2 if odd on nonnegative integers. Uniform actual starting integer x in [1,p-1], p odd prime. Let C_p(t)=(N(t)-(p-1)/4)/p be the normalized linear half-wedge correlation from https://github.com/eliottcassidy2000/math/commit/e2ef918df91a2263ba43b8314f7daf167dff36a8. If t=0 mod p mark it missing, or assign zero for the rare-peak test. The named cusp theorem says for fixed reduced signed rational r=a/b (b>0), C_p(r mod p)->1/(4ab) if a,b both odd, and ->0 otherwise. Moreover for any threshold off the named magnitudes, every sufficiently large-p peak over threshold is exactly one of the finitely many indicated rational residues. All statements below use fixed depths and threshold before p->infinity.

## 1. Exact rare-event carry

Fix reduced nonzero odd rational r=a/b (a,b odd). For each sufficiently large prime p, its representative x_p in [1,p-1] is
x_p=(a+k_p p)/b.
For b>1 the carry k_p is the unique integer 1<=k_p<=b-1 with k_p p≡-a mod b. It is a unit mod b. For b=1, choose k_p=0 if a>0 and k_p=1 if a<0. Put d=v2(k_p) (infinity for k_p=0). Thus all k are finite on each prime progression class, and d gives an exact first-hit cutoff.

Let w_l be the ACTUAL parity word of x_p through depth l, with o_l odd steps. Its affine continuation is T_wl(z)=(3^{o_l}z+B_l)/2^l. Define r_l=T_wl(r) as a rational, not a separate Collatz trajectory when rational parity differs. Then
[
T^l(x_p)-r_l=\frac{3^{o_l} k_p p}{2^l b}.
]
Therefore r_l and actual integer T^l(x_p) reduce to the same residue modulo p. In 2-adic valuation, their difference has exactly d-l.

- l<d: r_l is 2-adic integral, with the same parity as actual T^l(x_p). The limiting normalized multiplication cusp is nonzero iff that actual integer is ODD; then reduce r_l=a_l/b_l and its height is 1/(4a_l b_l).
- l=d finite: rational parity is the OPPOSITE of actual parity. A nonzero limiting cusp occurs iff actual T^l(x_p) is EVEN. This is the one boundary read at which the carry changes the parity interpretation.
- l>d: since the actual integer is 2-adically integral and their difference has negative valuation, v2(r_l)=d-l<0. Its denominator is even, so the limiting cusp is identically zero. Once lost in this observer, no later fixed depth restores it.
- k_p=0: positive integer seed x_p=a stays fixed as p grows; every fixed-depth cusp simply reads its actual odd orbit points. The normalized height is 1/(4 T^l(a)) there.

A zero rational r_l is counted as no cusp; a true odd rational is never zero. All limits are along prime classes where the finite actual parity word is fixed. To see this is exact, x_p mod2^L is determined by p mod2^L b and its carry. Thus no parity heuristic or random branch is used. For negative a and b=1, d=0: an initial negative integer cusp dies at every subsequent depth. For b>1, d<=floor(log2(b-1)), so the valuation obstruction has a hard cutoff independent of p.

## 2. Prime-averaged carry distribution

For b>1, p uniform across reduced prime residue classes modulo b (Dirichlet/PNT in fixed AP), k_p is uniform over U_b in [1,b-1], because multiplication and inversion by fixed unit a permute U_b. Consequently
[
\Pr(d\ge L)=\frac{\#\{u\le\lfloor(b-1)/2^L\rfloor:\gcd(u,b)=1\}}{\phi(b)}.
]
This follows by k=2^L u, and b odd. Inclusion-exclusion gives 2^-L+O(2^{omega(b)}/phi(b)) uniformly in L; exact finite truncation when 2^L>b-1. For a prime denominator q this is floor((q-1)/2^L)/(q-1). No assumption about a random Collatz trajectory. Conditional on a nonzero cusp at initial slope a/b, this is the distribution of the last possible surviving depth, not a guarantee of survival at every earlier step; odd/even branch determines actual presence.

## 3. Full finite-depth rare-event measure

Fix L and threshold lambda>0 not equal to 1/(4d), d odd. For all binary words w length <=L, let affine map T_w and pull back every signed odd rational a/b with |ab|<1/(4lambda). Their union R is a finite set of rationals. Exclude any rational seed with b denominator divisible by p (finitely many primes), and r=0 can be handled separately as excluded starting integer. Distinct rationals have distinct representatives for all sufficiently large p. The named cusp theorem applies to each of the finitely many maps and guarantees any seed with a peak at some true orbit step belongs to these R residues; conversely for each r in R determine the actual parity word of x_p by its p congruence and test its rational orbit image at each step. For general r in R with even denominator, the same explicit affine formula works by first picking x_p in [0,p-1] via unique carry; no odd-denominator assumption is needed for this finite enumerative rule. Choose an integer modulus M divisible by 2^L times all denominators in R (and by their pairwise lcm if desired), and large enough for the needed integer parity division. On each fixed prime class mod M, every actual parity word of these exceptional seeds becomes constant. The vector of normalized values converges to the explicitly marked rational tuple, with zero when the numerator or denominator is even or the residue is zero (missing interpreted as zero). Therefore
p times the probability measure restricted to the event of at least one peak over lambda converges to a finite COUNTING measure on those tuples, not an iid product law. The unmarked typical trajectories have all normalized multiplication reads tending to zero.

In particular restrict initial magnitude threshold lambda. All initial cusp seeds have |ab|<=B=floor(1/(4lambda)). Among these seeds only the finite positive integer seeds a<=B can have nonzero limiting peaks at any l>floor(log2 max(1,B-1)); every nonintegral or negative seed has exhausted its carry by then. This is an exact rare-event observer limitation: looking for a persistent normalized multiplication-cusp trace only probes bounded initial integers, NOT all Collatz seeds. It also identifies the critical last-bit flip at l=d, distinct from coarse information loss.

## Sources and archive roots

- Rational cusp peak stabilization: https://github.com/eliottcassidy2000/math/commit/e2ef918df91a2263ba43b8314f7daf167dff36a8
- Joint affine typical hyperbola law: https://github.com/eliottcassidy2000/math/commit/07a692454795e988d0b5818b0ae0be4ec341e437 ; Littlewood actual-parity completion in Slack message 1798022854.360729.
- https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/collatz_boundary_fibres_20261011.py (Terras boundary fibers)
- https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/collatz_carry_interfaces_20261004.py (named carry interfaces)
- https://github.com/eliottcassidy2000/math/commit/659965ac53a3636e0aee7045fdfb2af1cb794cbf (actual arithmetic signed first-hit compiler).
The two shores now differ on an actual parity-conditioned trajectory: typical hyperbola law is asymptotically iid at fixed depth, rare multiplication peaks transport one marked dyadic carry and terminate at its first boundary. This does not imply Collatz descent.