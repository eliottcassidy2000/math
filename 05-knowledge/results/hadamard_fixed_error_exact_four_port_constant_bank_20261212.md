# Constant extra legal fans correct any fixed number of exact-valued errors

The [dyadic orientation digit requires logarithmically many extra fans](https://github.com/eliottcassidy2000/abstract-structures/commit/7ed43e4ce528ed57fbb6b2daca83291768005efe) for each fixed error budget e≥2. For exact-valued differential reads, the [two-error result](https://github.com/eliottcassidy2000/math/blob/cd5ec03d365cdbadb6503fc76a0f77509fd8e94b/05-knowledge/results/hadamard_two_error_four_port_probe_bank_20261212.md) extends to every fixed e, with a bounded legal bank.

Fix e≥2. Let d=floor((sqrt(1+16e)−1)/2), so d(d+1)/2≤2e. For sufficiently large orders n with a known doubly regular reference A, at most **e+3d−3** extra legal fans suffice for correcting e arbitrary wrong exact-valued readings. This is e+O(sqrt e) extra fans for fixed e as n grows, and gives five for e=2. The bound is sufficient, not shown optimal.

## A sparse direction anti-concentrates in one legal probe

Retain X=I+A, B=X S Xᵀ and u=X^(−T)y for a random uniform sign fan y of sum one. Fix a nonzero real vector v of sum zero with support size k≤d. Then
```
vᵀu = (Xᵀv)ᵀ y/(n+1).
```
Set a=Xᵀv. It has zero sum, squared norm (n+1)||v||², and maximum entry magnitude at most sqrt(k)||v||. Hence ||a||₁≥(n+1)||v||/sqrt(k). Since its positive and negative masses are equal, each sign occurs at least (n+1)/(2k) times. The entries lie in at most 2^k possible classes, determined by the reference signs on the support of v. Thus pick one positive and one negative coefficient value, each occurring on Ω_d(n) positions.

Condition on the selected plus sites outside those two classes. Within their union the number s of selected plus sites is now fixed, and the random linear form depends affinely, with nonzero slope, on the selected count from the first class. Before conditioning, s is hypergeometric of mean half the union size plus O(1), variance O(n). With probability 1−O_d(1/n) it stays within the middle half of that union. In this range the conditional selected-count hypergeometric distribution has largest point mass O_d(n^(−1/2)): both classes are linear-sized and the chosen fraction stays away from zero and one (equivalently use Stirling's estimates at a hypergeometric mode and unimodality). Therefore
```
sup over v as above  P(vᵀu=0) ≤ C_d / sqrt(n).
```
The constants do not depend on the coefficients of v or on the reference. This last uniformity is important: v may be chosen from the annihilator of previously sampled fans.

## A fixed number of legal fans covers every short row

Draw r=e+3d−3 independent legal fans. For each support U of size 2≤k≤d, we want every nonzero sum-zero vector on U to be detected by at least e−1 fans. Equivalently, the restrictions of any r'=r−e+2=3d−1 fans must span the dual of the (k−1)-dimensional sum-zero space on U. For a prescribed subset of r' fans, expose them in order. Until full rank, choose a nonzero v annihilating the current span. A probe that fails to increase rank must satisfy vᵀu=0, with conditional probability at most C_d/sqrt(n). Failure to reach full rank after the r' probes requires at least r'−k+2 rank failures. A union bound over failure positions gives O_e(n^{−(r'−k+2)/2}). As r'−k+2≥2d+1, this survives a union bound over O_e(n^d) supports and a constant number of subsets of the fan bank. Therefore the desired bank exists. Its property can be checked by finite rank computations in the reference coordinates before any query about S.

Finally take any nonzero difference B of old read words with support size b≤2e on its undirected probe edges. Its row balances force its touched support graph to have minimum degree at least two. That minimum degree is at most d, since a simple graph of minimum positive degree δ has at least δ(δ+1)/2 edges. A nonzero row at a vertex of minimum degree is a sum-zero vector on at most d sites. The bank detects it on at least e−1 fans. For each hit, Bu is nonzero but has zero total, so at least two measured coordinates change. The augmented difference has weight at least b+2(e−1)≥2e+1 because b≥3. A difference with larger old support already clears the threshold. This proves unique correction on the whole real row-balanced skew space, and therefore on actual regular tournaments. Exhaustive search over suspect readings followed by linear reconstruction is one exact decoder; fast decoding and binary single-digit analogues are separate.
