# The marked parity estimate missing from the 1+2 Goldbach proof

The attached [Li–Shen v2, §2.1 and Theorem 3.1](https://arxiv.org/html/2612.02559v2) supplies a positive weighted count for a prime plus a squarefree number with one or two factors. It does not supply binary Goldbach. Here is a one-sided target that keeps their integer weight, the named complement, and the exact loss tolerance, rather than requiring a full Hardy–Littlewood asymptotic.

Let N be even, m=N−p, and W_N be the paper's Definition 2.2. Set `w_N(m)=max(W_N(m),0)`, and form
```
T(N) = Σ_(p prime, p≤N−2) m w_N(m),
D(N) = Σ_(p prime, p≤N−2) m w_N(m) μ(m).
```
Every positively weighted complement is squarefree with Ω=1 or 2, so the exact identity is
```
T(N)−D(N) = 2 Σ_(p,m both prime, p+m=N) m w_N(m)
```
The small- and large-complement weights are not symmetric; use 2≤w_N(m)≤4 on every prime complement. Let R(N) count ordered binary representations. Exchanging p and m gives Σ m=(N/2)R(N) even for the midpoint representation, hence
```
2N R(N) ≤ T(N)−D(N) ≤ 4N R(N).
```
Since T dominates the signed sum in their equation (2.1), its lower bound in v2 gives an explicit sufficient target:
```
D(N) < N²/(2·10¹¹ log² N).
```
A uniform o(N²/log² N) estimate for D would suffice, but is stronger than this one-sided target. This is a specified remaining estimate, not a result obtained from the paper.

## Why a fixed residue table does not read the sign

The positive score does not distinguish a large prime complement from a product of two large primes: each scores four. For any fixed modulus Q and reduced class a mod Q, for each sufficiently large X the interval [X,2X] contains both a prime congruent to a and a squarefree semiprime congruent to a, with both factors larger than (4X)^(3/10). For the semiprimes choose distinct primes r≡1 and s≡a mod Q in [√X,(7/5)√X], using the prime number theorem in fixed progressions. For example at scale N=even integer near 4X, both candidates occur above the weight's small-complement range. They have opposite μ but identical W_N=4 and identical residues at every divisor of Q. The same argument works in [cX,dX] for any fixed 0<c<d by taking both factors in [√(cX),√(dX)]. This concerns the complement labels only; it does not assert that the reflected N−m is prime for either candidate. It diagnoses what the local tests of those labels omit, rather than simulating actual Goldbach correlations.

The [Huang–Li theorem](https://arxiv.org/abs/2005.03811) gives a published conditional route using ordinary and Möbius-twisted distribution hypotheses whose levels sum to more than one. That is a separate estimate, not a consequence of the 1+2 positivity. In our marked tournament language, exchanging p and m pairs the orientations and removes the unmarked linear endpoint weight, while the sign of the named complement remains the essential read. The next analytic task is to keep that sign or a sign-sensitive upper bound through the sieve switch.
