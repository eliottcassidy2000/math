# Actual coherent MRB Galois phases: vertical support theorem for convergent conjugate sequences

Combine [finite normal closure](./shannon-mrb-full-normal-closure-dyadic-four-phase-wrap.md) with Kaczynski's [bounded all-prime phase theorem](./mrb-all-prime-phase-bank-nonlinear-gaussian-tail.md). The mark θ_p=4π ε_p for odd p, ε_p∈{±1}, θ_2=0, is not merely an analytic twist: every entire infinite sign sequence really is an automorphism of the union of the finite normal closures.

Indeed set the cyclotomic multiplier a=1 and, in each finite field E_N, set b_2=0 and b_q=2ε_q mod M_q for odd q. The parity seams all hold (even b). These are genuine automorphisms by the exact finite normal-closure theorem, compatible under restriction since the positive prime radical generators are consistent and the M_q divide their subsequent orders. The union automorphism fixes every root of unity and acts by
n^(1/n) ↦ n^(1/n) exp(4π i Σ_(p odd) ε_p v_p(n)/n).
No assertion is made that an automorphism of the union acts continuously on the MRB limit, or that the limit belongs to that union.

Write C for the untwisted MRB constant, and R(ε) for the uniformly absolutely convergent nonlinear residual of the cited phase theorem. The sequence of actual transformed finite partial sums converges iff
L(ε)=Σ_(p odd) ε_p/(p−1)
converges; its value is C+R(ε)−4πi log 2 ·L(ε). The function R is continuous on the compact full sign bank X={±1}^{odd primes}. Define the compact real image K={C+Re R(ε):ε∈X}.

**Support theorem.** The closure of all finite limits of these coherent conjugate sequences is exactly K+iR. Moreover if ε are independent fair signs, the resulting complex random limit has support exactly K+iR.

Proof. All convergent sequences have real part in K, hence closure lies in K+iR. Conversely fix target x+iy with x∈K, and choose ε* realizing x in the compact real image. For any tolerance, fix a long prefix of ε*; uniform absolute summability ensures both real and imaginary parts of R change by less than that tolerance whatever the remaining signs. The positive tail weights 1/(p−1) tend to zero but have divergent sum, by reciprocal-prime divergence. Choosing each next sign toward any prescribed target yields a convergent signed tail to exactly that target: while the discrepancy has one sign it decreases monotonically until crossing, and the overshoot tends to zero. Thus choose the tail to set C+R(ε*)−4πi log2 L(ε) at the desired imaginary coordinate. Continuity of R makes the actual complex limit arbitrarily close to x+iy.

For the random statement, for every fixed prefix the remaining signed weighted sum has support all R. To see it, take the same greedy choice up to a sufficiently long finite point, realizing the target to arbitrary accuracy with positive probability of that finite pattern. The remaining random tail has variance tending to zero, since Σ(p−1)^{-2}<∞, and therefore lies close to zero with positive probability by Chebyshev. This event intersects the fixed prefix and leaves the nonlinear remainder uniformly close to its representative. Thus every neighborhood of x+iy has positive probability.

The same theorem holds with signed integer banks ε_p in {−1,0,1}, allowing the untwisted real value C itself as a guaranteed member of K. In particular coherent automorphisms that fix arbitrarily large finite radical carriers have transformed-sequence limits arbitrarily close to C+iy for any real y. This is a sharp demonstration of the missing continuity bridge: algebraic coherence and arbitrarily long agreement of partial sums do not imply agreement of the complex limit.

This combines actual Galois transport, the signed prime nonlinear residual, and the compact-versus-indiscrete viewpoint: the compact real residue is a continuous function of the marked bank; the noncompact imaginary direction is created by the conditionally convergent reciprocal-prime linear layer. It proves no irrationality or transcendence claim for C.
