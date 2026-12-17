# A log-squared price for omitted twin-count blocks

The [all-fixed-moment inverse](https://github.com/eliottcassidy2000/math/blob/ff7a5adbabd31fa1b14c215eaa4233fa49e51451/research/hardy-littlewood-density-one-prime-block-all-moment-inverse.md) gives O_r(η+q^(1−1/r)) when the short-block pool has error at most η outside a fraction q of reports. Keeping the dependence on the sieve order gives a single explicit asymptotic bound:
```
limsup shell mean |normalized twin count−1|
   ≤ C [η + q log²(2/q)].
```
Here q is a fixed upper bound on the limsup of the actual bad fraction, η≤1/20, and the block lengths are at least a fixed positive multiple of log²X as in the cited theorem. The constant is independent of q and η. This is an iterated/asymptotic estimate: the proof fixes a moment order depending on q before sending X to infinity. It does not assert a finite-X bound uniform for q=q(X)→0, or that q is small for primes.

## Average the singular series exactly before spending a moment

Let s₂ be the twin singular series. Fix k, set h_1=0 and choose h_2,…,h_k in [1,L], discarding repeated starts or offsets differing by 2. For the 2k marked forms with offsets {h_i,h_i+2}, as L→∞,
```
(1/L^(k−1)) Σ_(h_2,…,h_k) S({h_i,h_i+2}) → s₂^k.
```
For a fixed finite set of primes, CRT gives this immediately. For each p, if the base variable n and the offsets are uniform mod p, the k variables n,n+h_2,…,n+h_k are independent uniform residues. All must avoid the same set of residues for a twin pair. Divide by (1−1/p)^(2k) to get exactly the kth power of the local twin factor. The discarded O_k(1/L) of offset vectors do not affect the truncated average.

Here are tail details for passing from truncated to full series. Away from primes dividing a nonzero cross difference the large-prime factors are 1+O_k(p^−2). At collision primes >2k the log correction is O_k(1/p). For each nonconstant cross difference h_i−h_j+a, a∈{−2,0,2}, each fixed integer value has O_k(L^(k−2)) realizations. Thus the average log tail beyond y>2k on admissible truncated rows is O_k(1/y+log L/L), by counting divisibility and summing first over p; weights with a truncated veto are zero on both sides. The standard fixed-pattern difference-product majorant provides bounded second moments for both the full and truncated series, uniformly in L,y: the moments of (n/φ(n))^B have bounded mean for fixed B by its positive squarefree expansion, then apply Hölder over the fixed list of differences. Constant differences contribute fixed factors. Markov plus Cauchy–Schwarz now gives convergence of the mean difference, first L→∞ and then y→∞. This is the k-pair version of the [parallel two-pair local normalization](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md), not an independence statement about primality.

## Use the explicit tuple-sieve prefactor

Let m_j count starts in each full block, J the number of blocks on [X,2X], and μ=s₂ L/log²X. Anchor each ordered k-tuple at its smallest start (k choices for its position), drop the same-block condition after fixing the offsets, and sieve over n in (X,2X]. For fixed k and X→∞, [Lichtman–Teräväinen, Lemma 2.3](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA#sec2) gives prefactor 2^(2k)(2k)! for 2k forms, up to a factor 1+o_k(1). Using the larger range n≤2X costs at most another absolute factor. With L≤X/2, J≥X/(2L); overlaps at difference 2 are impossible here for actual twins. The exact mean just proved thus gives
```
limsup_(X→∞) (1/J) Σ_j (m_j)_k / μ^k ≤ 4k · 4^k (2k)!.
```
The constant s₂^k cancels, which would not be justified by a generic O_k(1) average. Since μ is bounded below, conversion to ordinary moments yields
```
limsup (1/J) Σ_j (m_j/μ)^r ≤ (C r)^(2r).
```
One explicit check on the order: the Stirling coefficient for k blocks is at most binom(r,k) k^(r−k), by choosing one representative per block and then assigning the others. Combine it with (2k)!≤(2r)^(2k) and absorb μ^(k−r) and the binomial sum into an exponential-in-r factor. If μ→∞ only the top falling factorial contributes for fixed r.

## Apply the terminal charge

The [terminal-spike estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/e1472abb962d2717113e4a182fc23070f1a36c99/abstract-concepts/hardy-littlewood-density-one-pool-sharp-outlier-stability.md) charges the large-count contribution only to a union of four translates of the bad set, and the bounded remainder contracts. For every fixed r the omitted mass thus bounds the averaged inverse error by O(η+q)+O(r² q^(1−1/r)) in limsup. Take r=max(2,ceil(log(2/q))) to get the displayed log-squared loss. At q=0 take the limit q↓0. The same computation gives a stretched-exponential upper tail exp(−c√u) for any limiting law of normalized block counts.

This is a log-squared penalty on **exceptional count blocks**, not the [double-log-squared penalty on exceptional shifts in the singular series](https://github.com/eliottcassidy2000/abstract-structures/blob/02bc2e91719d200084990d25665486b4d15821f8/concepts/guarded-computation/parallel-twin-shift-sharp-exceptional-mass.md). The former uses a (2k)! cost for actual prime tuples; the latter prices local weights only. No lower arithmetic correlation or optimality of this new upper bound is claimed.

AI-assisted derivation.
