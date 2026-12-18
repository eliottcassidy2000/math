# The Armstrong third-shift orientation ratios have an atomless limiting law

The [fixed-shift CRT construction](https://github.com/eliottcassidy2000/math/blob/dfd6b019a1d1faf88617d4fb7b1d3e735888ee02/research/armstrong-third-shift-crt-orientation-reversal.md) makes the wheel ratio arbitrarily large or small. That by itself says nothing about typical shifts. For h drawn uniformly from the positive multiples of six up to H, the log ratio converges in distribution to an **atomless law with full support on the real line**, explicitly an independent random Euler sum. In particular either sign wins on a positive asymptotic proportion of such shifts, not just on exceptional CRT examples.

Use the local surviving fractions D_p^±(h) from the collision formula and define g_p(j)=log(D_p^+(j)/D_p^−(j)) for j in F_p and p≥5. Independently for every p≥5 choose J_p uniformly in F_p. The limiting log ratio is

    Z = log(4/5) + Σ_(p≥5) g_p(J_p).

For each p the two collision values j=2 and j=−2 contribute +1/p+O(p^−2) and −1/p+O(p^−2) respectively; all other values are O(p^−2), with absolute constants. In particular E|g_p(J_p)|=O(p^−2). The sum converges absolutely almost surely and in L¹, by summing the expected absolute values.

## Passage from integer shifts to independent primes

For finitely many primes, CRT gives convergence to the independent uniform residues, because no p≥5 divides six. For the tail at prime cutoff Y, the mean absolute error among multiples of six up to H is at most

    C Σ_(p>Y) 1/p² + (C/H) Σ_(p≤H+2) 1/p.

Indeed the noncollision estimate always applies after subtracting an O(1/p) charge for each collision, and each of the collision congruences has empirical probability ≤1/p+O(1/H); beyond H+2 neither can occur. The bound tends to O(1/Y) as H→∞ (the integer harmonic bound suffices for the last sum). This proves weak convergence by testing bounded Lipschitz functions and then letting Y grow.

## Atomlessness and both signs

For all sufficiently large primes, the two collision values are strictly ordered and separated. Given whether the collision event J_p∈{2,−2} occurs, each such event supplies a fair choice between those values independently. Infinitely many collisions occur almost surely in the independent model, by divergence of Σ_p 2/p. To bound any possible atom, condition on the collision indicators and all noncollision residues, and condition also on the choices outside a finite group of r collision primes. Within that group, subsets giving the same value are an antichain: changing any coordinate from its lower to its upper option strictly raises the sum. The elementary maximal-chain bound gives at most binomial(r,floor(r/2)) of the 2^r outcomes at any point. Taking r arbitrarily large gives no atoms. The use of conditioning is legitimate because the series converges absolutely almost surely; equivalently one can apply this bound to the first r collision coordinates and then integrate over all the remaining randomness.

For full support, fix any open target interval. Prescribe finitely many initial residues arbitrarily; then start far enough out that the remaining noncollision absolute total is uniformly as small as desired and each collision step magnitude is tiny. Use a finite run of positive collisions or of negative collisions to move toward the target (both corresponding reciprocal sums diverge), stopping before overshoot exceeds one small step. The prescribed finite prefix has positive probability. The remaining tail has positive conditional probability of arbitrarily small magnitude as the starting cutoff tends to infinity, by the L¹ tail bound and independence. If necessary prescribe intervening finitely many residues to be noncollisions, whose total effect is already small. Thus every open interval has positive probability. In particular the law of Z has no mass at zero and gives positive probability to both signs, so weak convergence implies actual limiting proportions for the two wheel orientations across these shifts.

This is a distribution of *ratios of local candidate densities* over a varying shift. It is not the ratio of separately averaged densities, and it neither assumes nor implies an oriented asymptotic for actual Armstrong twin or triple primes.
