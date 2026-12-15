# Rare common multipliers have a uniform log-share simplex and an independent marked disk

[Erdős's multiplier tail](https://github.com/eliottcassidy2000/math/blob/5df8ffdcd2c352d0a4b9da7220961967c15fa198/research/joint_haar_multiplier_power_log_tail_20261215.md) gives a scalar probability. [Hadamard's size-biased half-box](https://github.com/eliottcassidy2000/absolute-shtuka/blob/48020cd96f461add7d829b563cecb75e4bbbc8d6/research/joint-haar-multiplier-size-biased-envelope.md) changes the sampling measure. In the original Haar law, condition instead on a single large threshold. This yields a different geometric distribution of prime contributions, with a real-space mark that can still be read.

Use the joint short-line construction from the tail note, with r=|S|≥2, D=∏p^t_p, 0<e<1, multiplier M=∏p^d_p and oriented primitive line w up to global sign. Let X→∞ with log X=o(min t_p), and optionally fix any finite joint slope jet before sampling. Condition on a joint short line **and** M>X. Then these three variables converge jointly and independently:
1. The vector of shares (d_p log p/log M)_p converges to uniform probability on the (r−1)-simplex, equivalently Dirichlet(1,…,1).
2. The excess log(M/X) converges to a standard exponential random variable.
3. The vector Mw/(e√D), considered modulo overall sign, converges to uniform area on the real unit disk modulo sign. In particular the radius has CDF u² and the angle is uniform modulo π, independently of the prime shares and the excess.

For two primes the split of a large loss is uniform from one axis to the other; for three primes the typical allocation lives in a filled triangle, not on its three edges. This is a statement about large-threshold conditioning, not about the heavier reweighting by M and not about a fixed arithmetic slope.

## Thin shells with angular restrictions

Set a_i=log p_i and L=log X. For fixed z≥0 and h>0 count all nonnegative integer tuples with L+z<Σa_i d_i≤L+z+h. Impose additionally that (a_i d_i/L)_{i<r} lie in a Jordan-measurable subset B of the simplex projection Δ={u_i≥0: Σu_i≤1}. The count is
```text
( h vol(B) / ∏ a_i ) L^(r−1) + o(L^(r−1)).
```
First take B to be a box strictly inside Δ. At fixed d_2,…,d_(r−1), the allowed d_1 form an interval, and admissible d_r are the integers in an interval of length h/a_r. Its lower endpoint rotates mod one in steps −a_1/a_r as d_1 varies. That step is irrational by prime factorization. The count of integers in the interval is a bounded Riemann-integrable function of the phase, of period one and mean h/a_r. Its average over the d_1 interval converges uniformly in initial phase, by the geometric-series proof of the Weyl criterion plus upper and lower approximation. Multiply by the remaining coordinate counts. Extend from interior boxes to B by finite inner and outer box approximations. The boundary strip of Δ has negligible normalized count: each column in the first r−1 indices has at most 1+h/a_r integer lifts (up to rounding to an integer bound). The same bound shows that the O(1/L) change replacing Δ by the actual feasible projection has negligible contribution. This also proves that replacing L by Σa_i d_i in the shares makes no difference in bounded excess shells.

Weight the shells by exp(−Σa_i d_i), multiplying by the product of the geometric coefficients in the deficit law. Refine the partition of a bounded interval of z, squeeze the exponential by the endpoint weights and integrate. The faces d_i=0 arising from extra atoms have lower-order total mass by the lower-dimensional estimates in the tail note. The part beyond excess K can be discarded uniformly as K→∞ using the scalar tail evaluated at Xexp(K). After dividing by the full tail, the share measure is normalized volume on Δ and the excess has density exp(−z). In particular the distribution of the largest share is the usual simplex slicing formula
```text
P(max share ≤ u) = Σ_(j=0)^r (−1)^j binom(r,j) (1−ju)_+^(r−1)
```
by inclusion–exclusion and translating each j-fold face event by u. This yields a quantitative test of whether one marked prime accounts for most of a rare loss.

## Keep the real mark through the same shell count

For assignments with X<M≤X² the primitive disk available to w has radius R=e√D/M→∞ uniformly in the given regime. Counting marked primitive directions with normalized vector w/R in a fixed disk sector multiplies the disk main term by the sector's area fraction. The old congruence and y-unit restrictions give the same fixed density as for the full disk. Count in the finitely many fixed residue classes with O(R+1) boundary error for a circular sector, followed by the usual coprime Möbius truncation. Radial cutoffs give the same statement for annular sectors, and sector approximations identify the uniform disk law. The relative factor is uniform over the intermediate multiplier window, and that is also the window on which the finite-depth deficit law has uniform relative error. The bound O((1+log X)^(r−1)/X²) for the rest is negligible as in the tail note. This proves independence from both shares and excess at the finite depths specified above.

**Scope.** A scalar tail can identify the total rarity yet fail to identify either the division of valuation debt among primes or the real direction. Here the joint law has all three reads; it neither recovers a prescribed arithmetic mark nor identifies the absolute-shtuka comparison.
