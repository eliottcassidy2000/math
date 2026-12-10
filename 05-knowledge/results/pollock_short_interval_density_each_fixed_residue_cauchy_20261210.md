# The Pollock short-interval lower bound survives every fixed periodic restriction

December 10, 2026. A conditional-slice version of [the common-center endpoint sieve](pollock_center_bank_cubic_step_endpoint_cauchy_20261210.md).

**Theorem.** Fix a modulus M. For each residue r mod M and all sufficiently large X, throughout C_M X^(2/3)≤L≤X there are at least

    c_M L min(1, L / [X^(2/3)(log X)^(3/2)])

integers N∈[X,X+L], N≡r mod M that are sums of five nonnegative tetrahedral numbers with a common positive prime center for the two symmetric pairs. Both constants depend on M but are uniform in r. This is a positive lower bound on each fixed slice, not density one or uniformity for growing M.

## Choose the residue of the singleton, not just its parity

Keep T(x)=(x³−x)/6 and the [existing construction](pollock_center_bank_cubic_step_endpoint_cauchy_20261210.md), with centers a∼Y, Y=floor(L^(1/3)/100), and singleton window length J=floor(L/(100X^(2/3))). For large X, a is prime and coprime to M.

Require the residual sum of two squares s to lie in the class

    s≡a^(-1)(r−4T(a)−T(c)) mod M.

Choose one residue class for c modulo 6M so that this is a *unit* residue that is a sum of two squares locally at each prime dividing M. At each odd p^k∥M choose c congruent to either 1 or 2 modulo p^k (use p^(k+1) at p=3). Since T(1)=0 and T(2)=1, one of these choices makes the displayed s nonzero modulo p. Every unit mod an odd prime power is a sum of two squares: modulo p use the split product or the norm from F_(p²), and lift a solution with at least one unit coordinate. At 2^k, force this s to equal 1: the even branch T(2z)=(4z³−z)/3 is bijective mod 2^k, since its reduction mod 2 is bijective and its derivative is odd. Specify the resulting even c mod 2^(k+1). The Chinese remainder theorem combines the choices, and the periodicity of T(c) mod M with period 6M handles the original integer window. When J≥12M there are ≫_M J such c in the window, and a cubic residue mod a can still account for at most three, since J≤Y≤a.

## Uniform lower bound in each admissible unit class

For fixed M, every unit residue t represented by two squares mod M contains ≫_M Z/√log Z positive integers ≤Z that are actual sums of two squares. Here is an elementary reduction to the unrestricted Landau estimate, avoiding a uniform sieve in progressions.

First a positive proportion on the Landau counting scale is coprime to M. Strip off the full M-smooth prime-power factor d from any sum of two squares. The remaining integer is still a sum of two squares: all primes 3 mod 4 retain even valuation. For d≤D fixed, this decomposition contributes at most a fixed multiple of the coprime count up to Z. For D<d≤√Z, the Landau upper bound gives O(Z/√log Z) times the tail ∑_(d>D, d M-smooth) 1/d, made arbitrarily small by taking D large depending on M. For d>√Z the trivial upper bound contributes O_M(Z^(3/4)) by convergence of ∑_(d M-smooth)d^(-1/2). The Landau lower bound proves the claim about coprimality.

The represented unit residues form a subgroup of the finite unit group, by multiplicativity of sums of two squares. For each such residue u, fix an actual positive sum of two squares in class t/u; it exists by the subgroup observation and CRT lifts of the two coordinates. Pigeonhole the coprime sums of two squares up to Z divided by the largest multiplier, then multiply that entire most populous class by its fixed multiplier. This is injective and lands in class t below Z. There are only finitely many t, so the constants are uniform for fixed M.

Taking Z=(a−1)² gives ≫_M Y²/√log X distinct s per retained singleton. Choosing one singleton per residue mod a makes the resulting actual N progressions disjoint as before. Each prime-center set retains ≫_M JY²/√log X points in the *specified* residue r mod M.

## Overlaps do not increase

The endpoint paper's pair-overlap estimate was proved for the full singleton intervals and full sums of two squares, before any thinning. Both the residue restriction on c and the restriction on s can only shrink overlaps. Apply its first/second moment argument to the new sets, losing only constants depending on M. The lower size requirement on L guarantees enough eligible singleton values. This proves the theorem.

In particular the lower bound is not merely a global-density contribution concentrated in some fixed periodic subset. Making M grow with X, or proving enough about the complement to settle pointwise Pollock, would need new estimates.
