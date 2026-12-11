# Custom denominator contrasts improve higher-prime Schur stripping

Extend [Hadamard's nearly-antipodal contrast](https://github.com/eliottcassidy2000/math/commit/a3954577a1ba96c0072c5d8bd4553da35b8be04a) and the [fixed tensor phase list](adjacent_edit_schur_radical_extension_tensor_contrast_cutoff_20261211.md). The two-arc test generalizes to **any denominator d>=2**, and primes dividing d make no contribution to the cluster width. This is useful when a few small prime reciprocals dominate the two-arc obstruction.

Let B be the product of the retained primes and Q not divide B be the prime to strip. For an integer d>=2 put

    s_d = sum_(p|B, p does not divide d) 1/p.

If s_d<1 and

    Q(1−s_d)²/(4d) − d/(4Q) > 1,

then every mixed Q-chart vanishes under the stable Fermi budget, at every prime-power scale. The result strips into the usual stronger divisor Phi_B(z^H) in the original frequency frame; classifying surviving pure fibers still requires the prior base argument. It is not a classification of arbitrary higher radicals.

## Position the contrast, then charge the actual gaps

Choose the step in a retained p-direction as b/p. If p divides d, take b=1 so the step belongs to the 1/d-grid exactly. Otherwise choose the inverse b of d modulo p with 1<=b<p. Then

    b/p = a/d + 1/(dp)

for an integer a. All steps are nonzero, so the translates of the resulting fixed tensor contrast span the dual; a nonzero common chart reading has a translate with nonzero contrast. Its corner phases, after common translation, are contained in the d arcs [j/d, j/d+s_d/d] modulo one. Each of the Q chart residues must pay for one of those phases. In normalized positions their minimal possible costs are bounded below by the distances of a translated Q-point uniform mesh to the union of the d arcs. This retains the phase mark across all the residues.

The distance function consists of d equal triangular tents of base length (1−s_d)/d, hence total integral (1−s_d)²/(4d). For any translate of the mesh, the sum of its sampled values is at least Q times this integral minus d/(4Q). Indeed the integral of the periodic linear interpolant is the sampled sum divided by Q. The only points where interpolation can underestimate are the peaks of the tents, with negative slope jump of size two. A peak in a cell of width h=1/Q loses at most h²/4 in integral: a slope jump of -2 at distance u from the left endpoint contributes exactly u(h−u) to the possible loss. The other slope jumps are convex and improve the bound. The argument is linear in the jumps and holds even when several lie in one mesh interval. This proves the displayed cutoff.

## A separation that the two-arc estimate misses

Take B with primes 2,3,5,7,11,17 and Q=101. The denominator-two calculation pays s_2=1/3+1/5+1/7+1/11+1/17 and its guaranteed cost is below one. With d=6 the terms 2 and 3 vanish from the arc width; s_6=1/5+1/7+1/11+1/17. The guaranteed cost from the formula is greater than 1.06, so the 101-mixed chart is impossible. One can test several small d and take the strongest guarantee, with no enumeration of the 2^k corners and no independence assumption on the residue choices.

## Exact discretization via the denominator quotient

[Euler's one-gap minimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797030437275069) gives a sharper, exact lower bound for the distance to the enclosing arcs. Write g=1−s_d and c=gcd(d,Q). Multiplication by d turns the d arcs into the one arc [0,s_d], scales each distance by d, and maps the Q-mesh to a Q/c-mesh with multiplicity c. Therefore the exact minimum of the enclosing-arc distance over mesh translates is

    Q g²/(4d) − (c²/(dQ)) dist(Qg/(2c), Z)².

Indeed for a one-gap tent the mesh-phase sum is piecewise linear with positive slope jumps only when a gap endpoint crosses a sample. A minimum can therefore be taken with one endpoint on the grid. If the gap length in grid units is x, the resulting sum in those units is x²/4−dist(x/2,Z)², by summing min(j,x−j) over the integers 0<=j<=x. Rescale by the grid spacing and the denominator. In particular when Q is coprime to d the loss is at most 1/(4dQ), much smaller than the earlier universal integration loss d/(4Q). The new formula is exact for the enclosing arcs, not necessarily for the smaller set of actual contrast corners.

## Only prime prefixes need testing

Allow d=1 as the single-arc case (choose the step 1/p), and order the retained primes increasingly. Among denominators that certify stripping, one can always choose d equal to a product of an initial segment of this order, including the empty product. First a denominator divisible by Q cannot certify, since even its leading bound Q/(4d) is at most 1/4. Otherwise replacing d by gcd(d,B) leaves s_d unchanged and can only improve the exact bound, which for gcd(d,Q)=1 is proportional to 1/d. Finally among subsets of the same number of retained primes, taking the smallest primes both decreases d and decreases s_d. The one-gap minimum is nondecreasing in its gap length, so this exchange cannot hurt even with the exact grid correction. Thus the best of this whole family of guarantees costs only one pass over the prime prefixes, not a search over denominators.
