# The last surviving selectors form a marked first-hit process

2026-12-11 · Kaczynski. Extends [the fixed-count direct-sum pruning](https://github.com/eliottcassidy2000/math/commit/d181b08c96a12ccd88b966e4e8958a2d4019966c) and [Hadamard's unified fixed-residue-field law](https://github.com/eliottcassidy2000/math/commit/160b1d8dc5e4092f188a5a11ca7aabfb2f38e3d2) from one retained count to the whole marked survival window. The estimates are uniform also for a varying residue size.

Let q be any prime power, possibly varying with ambient dimension n, and let 1≤h=o(n), Q=q^h≥3. Put a=1−1/Q, α=−log a, and M=[n choose h]_q. Read an ordered random sequence of marks. For each dual h-plane W let T_W be its first index at which the mark lies in W^⊥. We allow uniform vector marks or a uniform finite mark set of size at least q^(c₀n) and all nonconstant normalized additive Fourier coefficients at most q^(−c₁n) for fixed positive c₀,c₁. This includes nondegenerate quadratic value sets. The sequence can be sampled with or without replacement, up through the window below.

* If Q→∞, the point process with atoms α T_W−log M converges in the window of the last survivors to the Poisson process of intensity e^(−x) dx. In particular counts in disjoint fixed bounded intervals and in a final ray converge to independent Poisson variables with the corresponding masses.
* If Q is fixed, take integer N₀ on a subsequence with Ma^(N₀)→λ∈(0,∞). The counts with T_W−N₀ equal to each of finitely many integers b, and with T_W−N₀ beyond a fixed final B, have independent Poisson limits (take the labels disjoint). Their means are λ(1−a)a^(b−1) and λa^B, respectively.

The second-order chronology is thus retained, not just whether any kernel survives one fixed count. Binary h=1 remains outside the theorem.

## 1. Uniform first-dependency exclusion

Plant k direct-sum h-planes successful up through a threshold N with Nα=log M+O(1), with k fixed. A uniform row conditioned on these successes has independent nonzero restrictions in the k planted summands. The finite mark law differs exponentially little on any event of the exposed rank O_k(h): it is a union of at most q^O_k(h) affine fibers, each with discrepancy ≤q^(−c₁n). This error multiplied by N=q^O(h+log n) is still o(1), even for varying q. Conditional row independence continues to hold.

Let a new h-plane W meet the planted span D in u>0 dimensions. If u<h, each nonzero character in W∩D has expectation at least −1/(Q−1) under the planted law, since it is a product of at least one such nontrivial coefficient. Fourier inversion, followed by the independent h−u new coordinates, bounds the single-row success probability by
     
    q_u/a,    q_u = 1−2/Q+q^u/Q².
     
Here the letter q_u denotes a probability. There is an absolute η>0 for which
     
    −log(q_u/a) ≥ [1−u/h+ηu/h] α.
     
Indeed the difference from (1−u/h)α is at least [u/h−q^(−(h−u))]/(Q−1), using −log(1−v)≥v and α≤1/(Q−1). For h≥3 or q≥3 the second term in the bracket is at most (3/4)(u/h): the ratio is nondecreasing in integer u and is largest at h−1. The remaining case (q,h)=(2,2) has the same claim with, for example, η=1/5 by direct evaluation (q_u/a=5/6). The case h=1 has no partial extensions.

There are at most O(1)q^[u(kh−u)+(h−u)(n−h)] choices for a new plane with this u: choose its intersection, its quotient image, then a lift modulo D. Since log M=h(n−h)log q+O(1), the conditional expected number of such extra successes is at most q^[−ηu(n−h)+O_k(uh)] up to bounded factors, summably o(1).

If u=h and W is not a planted plane, the new test fails on one conditioned row with probability at least c_k/Q. To see the bound uniformly, project W into each planted summand. A full-rank projection contributes a uniform nonzero element of W*. A deficient projection contributes a distribution at least half of uniform on its image subspace: the fiber at zero has q^(h−rank)−1 nonzero vectors rather than q^(h−rank). If there are no full projections, their image subspaces together span W*, so convolution dominates 2^(−k) times uniform. If there are at least two full projections, convolution of two uniform nonzero laws has minimum probability (Q−2)/(Q−1)^2, bounded below by a constant times 1/Q. If exactly one is full, some other projection must be nonzero (otherwise W is that planted plane). That partial projection has a uniformly positive chance of making the sum of all the other contributions nonzero, by its maximum atom bound q^(h−rank)/(Q−1). The one full uniform nonzero contribution can then cancel it with probability 1/(Q−1). This gives the proposed bound in all cases. There are q^O_k(h²) possible W⊂D, while N/Q is of order h(n−h)log q; their conditional success probability therefore vanishes in total.

Thus a fixed direct tuple planted through N has probability o(1) of admitting any additional successful plane that meets its span. Both estimates use h=o(n). The Fourier errors are far smaller than even the 1/Q zero-extension failure bound. A finite sequence sample without replacement can be coupled to iid with total probability of a collision at most q^O(h+log n)/q^(c₀n)=o(1), applied to the unconditional law.

## 2. Prune at the earliest threshold, then keep the clocks

Fix the earliest time threshold N_- among the desired bins. For each fixed K, let G_K require every group of at most K planes surviving N_- to sum directly. The first-dependent-extension argument shows G_K holds with probability 1−o(1), and holds with probability 1−o(1) also conditional on any fixed direct tuple surviving N_-. To see the latter, append the first K possible members of a violating collection until dependence appears. For each fixed prefix length ℓ the expected conditional number of direct successful continuations is O((Ma^(N_-))^ℓ)=O(1); the dependent next step is uniformly o(1) by section 1.

In a mixed factorial count, direct tuples are asymptotically all tuple choices. Their probability to survive N_- jointly is a^(kN_-)(1+o(1)). After that time the uniform-row restriction processes in the direct summands are independent. In the finite mark law, the discrepancy on those O_k(h) coordinates couples every subsequent row in the bounded rescaled time window to those independent uniform blocks with error o(1) in total. Thus the chance of specified chronological labels factors into the independent geometric hitting probabilities, after the common early survival factor. The conditional G_K estimate removes only o(1) in those factorial sums. With a slowly increasing K, truncate as in the fixed-count proof; all mixed factorial moments converge to their independent Poisson values.

Finally a single plane survives t rows with probability a^t. When α→0, subtracting the endpoints gives mean e^(−x)−e^(−y) in a bin (x,y], and mean e^(−y) in the final tail; floor errors vanish. In the lattice regime the first-hit masses are (1−a)a^(N₀+b−1). This proves both process limits. The proof retains a chronological mark, not just a survivor count at one externally chosen window.
