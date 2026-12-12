# Exact folded spectral cutoff: every optimal schedule is a unit-digit schedule

[Hadamard's binary doubling schedule](https://github.com/eliottcassidy2000/math/blob/6a7f411a27220210cc65b7d028ee38c3a247d572/research/folded_tilt_dyadic_schedule_optimal_exact_spectral_cutoff.md) kills the first 2^r−1 modes in r composition steps. This note classifies **all** optimal schedules and extends the result to any integer palette size b≥2, including composite b.

On the circle of length two, let one b-option stage at parameter t uniformly average the centered shifts
```
(2a−b+1)t,  a=0,…,b−1.
```
The shift distribution is symmetric, so it restricts to a folded operation on [0,1], as in [the cosine transport](https://github.com/eliottcassidy2000/abstract-structures/commit/f535f82a2b556cbb7ffb26c7f51aa1561156ba82). It can be interpreted as a mixture of ordinary folded tilts; for b=2 it is precisely K_t. This is a theorem about the limiting kernels, not a finite-composition approximation theorem.

**Theorem.** Among r b-option stages the greatest possible consecutive cutoff is b^r−1. A schedule attains it if and only if, in some order, its stages are
```
t_j = a_j/b^j,   1≤j≤r,   1≤a_j<b^j,   gcd(a_j,b)=1.
```
Every one of these schedules gives exactly the same full resulting shift law. With D=b^r, it is the uniform D-point grid on the circle, offset by one half grid spacing if b is even and unshifted if b is odd. Its surviving cosine mode Dq has multiplier (−1)^q for even b and +1 for odd b; all other modes vanish.

## Sharp cutoff and unique arithmetic form

The b-option multiplier at mode m is the centered geometric sum over a; it vanishes precisely when bmt is integral and mt is not integral. The r-step shift law has at most D atoms. Since the law is symmetric, killing the first D modes would make the D+1 complex characters of degrees 0,…,D orthogonal in a space of dimension at most D. Thus D−1 is the largest possible consecutive cutoff.

Now suppose the first D−1 vanish. In particular for each ℓ=0,…,r−1 the mode b^ℓ must be killed by some stage. This forces that stage to be a/b^(ℓ+1) with a not divisible by b. A stage cannot cover two distinct such modes: subsequent multiplication by b makes the relevant product integral and earlier multiplication has not reached the required denominator. Hence the stages are exactly the listed one-per-denominator choices except that coprimality has not yet been proved.

The same character orthogonality on degrees 0,…,D−1 forces the shift law to have D distinct atoms. With stages in increasing denominator order, the possible shift indices after ignoring their fixed centering and scaling the lattice step to 1 are
```
Σ_(j=1)^r a_j b^(r−j) d_j  modulo D,   d_j in {0,…,b−1}.
```
All these D addresses must be distinct, so they exhaust all residues. Reducing mod b leaves only a_r d_r, proving gcd(a_r,b)=1 even when b is composite. For any fixed final digit, subtract its contribution and divide by b; the same induction proves coprimality at every earlier stage. Conversely unit numerators give a bijection by exactly that digit-by-digit inversion. The atoms are therefore uniform.

Their centering is minus (b−1)Σ_j a_j/b^j. On the surviving frequency Dq it contributes phase (-1)^((b−1)q Σ_j a_j b^(r−j)). For odd b this is +1. For even b only the final numerator matters modulo 2 and it is odd. This proves the grid offset and full spectral identity.

In particular the binary optimal family consists of one odd numerator over every successive power of two. Those stages can be geometrically quite different one at a time, yet their full composed transport is identical. There are r!·∏_(j=1)^r φ(b^j) ordered optimal schedules.

## Exact finite midpoint mixing for arbitrary mixed radix

[Hadamard's dyadic midpoint construction](https://github.com/eliottcassidy2000/math/blob/2fe55728b48e969f417acf76902921acff952935/research/folded_tilt_exact_midpoint_grid_mixing.md) continues without requiring equal palettes. Choose integers b_j≥2, let L_j=b_1⋯b_j and L=L_r. Take stage j to be the centered b_j-option palette with t_j=a_j/L_j, where gcd(a_j,b_j)=1. Every shift preserves the midpoint circle grid of 2L addresses because it is integral in units 1/L. The uncentered shift indices are
```
Σ_j a_j (L/L_j) d_j modulo L,  0≤d_j<b_j.
```
They exhaust all L residues independently of the unit choices: reduce modulo b_r to recover the last digit, subtract it, divide by b_r, and repeat. Consequently the shift law on the unfolded midpoint grid is uniform on one parity class. Folding at 0 pairs index i with −1−i, which has opposite parity, hence maps either one parity class bijectively to the L folded midpoint addresses. The composition is exactly the uniform averaging matrix, from every starting address. No finite random-registration approximation is used.

This attains the support bound with heterogeneous branching. In any equal-choice stage construction whose full path count is B=∏b_j, exact uniform rows on L states require L|B just from integer path multiplicity, not only B≥L. The mixed-radix schedule realizes the minimal possible path count B=L for any prescribed factorization of L.

## The r binary certifying modes also give a stable address

For b=2 it suffices to observe the multipliers at 1,2,…,2^(r−1) (powers of two only). For each fixed r, if these r multipliers have magnitude at most ε and ε is sufficiently small, then after permutation
```
dist(t_j, {odd/2^j}) ≤ (2/c_r)^(r−1) ε / 2^j,
c_r=sin(π/2^r).
```
Here is a constructive proof. Let η=ε^(1/r). Each test at 2^(j−1) has some factor of magnitude at most η, so some stage lies within η/2^j of the corresponding odd-numerator grid (using arcsin η≤πη/2). The neighborhoods belonging to the different j are disjoint for η<2^(−r−1), since distinct dyadic levels are separated by at least the unit of the finer one. Thus the assignments form a permutation. At the assigned exact dyadic schedule, every nonassigned factor in any of the r tests has magnitude at least c_r. The cosine Lipschitz bound makes those factors at least c_r/2 when η is small enough in terms of r. The assigned factor then has magnitude at most (2/c_r)^(r−1)ε. Applying the distance-to-zero estimate again gives the displayed linear bound. So near-cutoff rigidity can be certified from just r measurements, without assuming approximate cancellation in all the intervening modes. The constants are allowed to deteriorate with r.
