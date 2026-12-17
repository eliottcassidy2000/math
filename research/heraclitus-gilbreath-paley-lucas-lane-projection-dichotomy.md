# Which Pascal lane projections inherit prime-string divergence?

This extends [Kaczynski’s dyadic last-lane theorem](https://github.com/eliottcassidy2000/math/blob/4f5892649e2414d2086bbc70325a39c70b57afc5/research/gilbreath-prime2-dyadic-last-lane-diverges.md) to arbitrary binary pools of low lanes and identifies exactly what can be reached using only the monochromatic-run hypothesis. Write d_j for depth-j parity on the normalized **source-point** right edge; the half-gap parity at depth j is d_(j+1). Let P be a fixed power of two.

**Positive statement.** For any fixed λ∈F₂^P with λ_0=1, and arbitrary fixed K,T, a finite true-prime prefix forces at least K values of
```
e_v = XOR_{0<=r<P} lambda_r d_(Pv+r)
```
to be 1 at indices v≥T, on every longer increasing odd-integer completion. The forced values need not be assigned to specific constituent lanes. The case λ=e_0 is exactly the last half-gap lane result.

**Boundary of the hypothesis.** If λ_0=0, monochromatic-run densities alone do not imply this divergence. After any prescribed finite genuine prime prefix there is an increasing odd-integer countermodel with subsequent gaps only 2 or 4, with positive lower densities of all fixed-length monochromatic residue strings in both mod-4 classes, but with the pooled charge *bounded* along infinitely many endpoints. This is not a prime counterexample and does not settle whether the even pools themselves diverge on the genuine prime array.

## Projection and positive proof

Use the normalized binary source word a_i=(p_i−1)/2 mod 2 and denote the endpoint by n=PH+s. For each full reversed block form its low Pascal transform; the aligned forward observations for that block are a_(s+Pq−r) with 0≤r<P and 1≤q≤H. By Lucas, the coefficient in transformed low lane u is
```
b_q(u) = XOR_{r subset-of u} a_(s+Pq−r)
        = XOR_{v subset-of (H−q)} d_(Pv+u).
```
The high address H−q is the same for all r, which is why it is necessary to align the block. Pool with λ. The resulting forward word f_q=λ·b_q has reversed Pascal coefficients e_v, after reindexing q from 1. On a constant source block with value a, its low Pascal transform is a e_0 because every nonempty submask lattice has even size. Thus f_q takes value a on both constant source phases exactly when λ_0=1.

For each fixed length L and residue s, a length-P(L+2) constant source string contains L consecutive full aligned blocks. At most P choices of starting source index select a given first aligned block, up to a fixed end convention. By [Maynard, Theorem 3.3](https://arxiv.org/html/1405.2593#S3.Thmthm3) these source runs have positive lower density for each of the two values and hence so do the length-L runs in f_q. Apply the [sparse-Pascal periodic-approximation obstruction](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md) to this forward word for each s. The finite prefix can be taken as the maximum across all s and enlarged by the finite shallow budget T. In each pool a nonzero coefficient certifies an odd contribution in at least one of its named lanes; it does not permit counting that contribution twice across overlapping pools.

## Countermodel for λ_0=0 under the run hypothesis

First make a synthetic word constant on each P-block, with successive block values alternating on dyadic intervals [2^k,2^(k+1)) in the block index. At every sufficiently large scale there are completed runs of both colors with lengths bounded below by a fixed fraction of the scale. Every fixed L therefore has positive lower density of starts of constant strings of length L in each phase. At each endpoint n≡P−1 mod P the whole reversed word is block-constant. Its low Pascal transform is supported only in lane 0, so every even-pooling functional λ_0=0 annihilates every high block coefficient.

Now overwrite the first M source entries by the given prime residues. At each aligned endpoint the reversed discrepancy is supported in its last M positions. Pascal transformation is lower triangular, so its coefficient error is also supported in the last M positions. The pool now has at most M nonzero coefficients at those same endpoints; positive run densities are unaffected. To realize the bits by an actual increasing sequence of odd integers, take the next prescribed mod-4 class by adding 2 or 4, beginning after the original exact prime prefix. This proves sharpness for arguments based solely on monochromatic runs and finitely many known prime sites. Genuine-prime information beyond those hypotheses may behave differently.
