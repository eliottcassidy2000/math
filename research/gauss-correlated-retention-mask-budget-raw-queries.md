# Retention-mask metadata: the spectral ceiling is strict, and raw questions have exact costs

Follow [Heraclitus's retention-slice score law](https://github.com/eliottcassidy2000/math/blob/d9c387fea7bd98d192bb14053efc7c24de526c6f/research/heraclitus_correlated_partner_read_masks_and_exact_one_bit_telemetry_20261215.md). A uniform m-subset R of k positions lists the reads retained; the others are silently replaced by fresh iid labels. Put W_e=1_{e⊂R} for position pairs e. In units of the single-pair score variance the observed information from metadata Z is sum_e E[E(W_e|Z)^2]. To get the retained fraction, divide by binom(k,2). No input word or labels are used in producing this metadata.

## A strict multi-symbol obstruction

For 3≤m≤k−2 and 3≤B≤k, **no** B-symbol metadata meets the spectral upper bound (B−1)λ₁ on the increase over no metadata, where λ₁ is Heraclitus's first Johnson eigenspace eigenvalue. This includes randomized metadata. It contrasts with the optimal one-bit membership question and with the equal-eigenvalue endpoint slices m=2 and m=k−1.

For equality, Cov(E[W|Z]) must have rank B−1, be supported on the first eigenspace (which is separated by a strict spectral gap), and equal λ₁ times the projection onto that subspace of dimension B−1. Every linear functional of W in this subspace then has zero conditional variance given Z. The resulting B−1 independent centered functions span all centered functions on the B positive-mass symbols. In particular the indicator of each symbol is, after centering, a first-eigenspace function of W itself. On the slice it is therefore a two-valued affine function of the membership bits. By the two-level argument in the cited proof, every such nonconstant function is a named membership bit up to complement. Any choices on two different positions have overlapping supports since both m and k−m are at least two. On one position only the two complementary answers can partition the slice. Thus B≥3 cannot attain equality.

## Exact optimality within raw membership questions

If the only allowed query is “did this named position survive?”, adaptively choosing a *new* position cannot increase information at a fixed number b of questions. Condition on the transcript. If s of the b answers are yes, the residual is a uniform h-subset of n positions with h=m−s and n=k−b. This is independent of the names chosen and holds by induction even when each choice depends on the preceding answers. The retained information conditional on that transcript is
```
C(s,2) + s h²/n + C(n,2) [h(h−1)/(n(n−1))]² .
```
The three terms correspond to two known survivors, one known survivor and one unknown position, or two unknown positions, respectively. Terms with empty indexing sets are zero. Averaging with s hypergeometric gives the exact b-query value. Repeating a queried position adds nothing.

The expected increase from one more new query in state (s,n,h), n≥3, is
```
[h/n · (1−h/n)] · n/(n−1) · [s + (h−1)²/(n−2)].
```
To see this, use the law of total variance for each pair's posterior probability when the next membership bit is revealed. Across pair types involving previously known survivors, the two coefficients of the Bernoulli variance sum to s+s/(n−1); across unknown–unknown pair types they sum to (h−1)²/(n−1)+2(h−1)²/[(n−1)(n−2)]. Add them. At n=2,h=1 the increment is s/2; when h=0 or h=n it is zero. This also yields an exact finite optimal-stopping recursion if raw membership questions have a price: choose between stopping at zero extra gain or taking the increment minus the price plus the expected future gain from the two updated states.

With three output leaves in a deterministic raw-query decision tree one first asks a membership bit and then splits only one of its two branches. The formula prices both branch options. In the three-of-six example both branches have increment 2/5 and prior probability 1/2. Thus the sharp retained fractions *in this query model* are 1/25 with no report, 3/50 with one bit, 11/150 with three leaves, and 13/150 with two full membership bits. The unrestricted optimum for three arbitrary metadata symbols is not asserted here.

Archive comparisons: [cycle-code robustness](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) separates a noiseless direction from budgets for additional reports; [same Frobenius different sign](https://github.com/eliottcassidy2000/math/commit/d2b3e3c8) motivates preserving the real score separately from alphabet size; [guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) motivates distinguishing a three-leaf adaptive code from two entire bits.
