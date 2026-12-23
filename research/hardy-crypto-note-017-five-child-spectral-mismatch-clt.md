# Cyclic 52/223 — 000017: spectral genealogy has a mixed-normal degree/entropy mismatch
Source: [pinned index opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000017-index-of-encryption-and-complexity-notes/README.md). Independent read-once Boolean function probability, explicitly extending Shannon's [five-child spectral genealogy](https://github.com/eliottcassidy2000/math/commit/fd67a08bf7699b06d0343048269e76f062367ad3). No inversion or cryptographic hardness question is investigated.

At each node combine five children by x1 XOR x2 XOR x3 XOR(x4 AND x5). Under squared Fourier-coefficient sampling on a depth-h read-once tree, every active node selects all first three and each of the last two independently fairly. Hence the offspring distribution is 3+Bin(2,1/2), mean4 and variance1/2. The terminal Fourier degree Z_h is generation size starting Z_0=1. Each support uniquely records its active subtree because every active child has nonempty descendant support. Thus its self-information I_h=-log2(weight) is exactly twice the number of internal active nodes:
    I_h=2 Σ_{j<h} Z_j.
The joint PGF with T_h=I_h/2 is P_0(z,u)=z and P_h=u P_(h-1)^3(1+P_(h-1))²/4.

## Exact mismatch and asymptotics
Let ε_j=Z_j-4 Z_(j-1), a martingale difference with conditional variance Z_(j-1)/2. Then telescoping gives
    I_h-(2/3)(Z_h-1)=-(2/3)Σ_{j=1}^h ε_j.
Hence the mismatch has mean zero and EXACT variance 2(4^h−1)/27. Also E Z_h=4^h, Var Z_h=4^(h-1)(4^h−1)/6, E I_h=2(4^h−1)/3. In particular at h3 the expected information is 42, the degree mean64, degree variance168, but the degree/entropy mismatch variance is only 14/3.

W_h=Z_h/4^h is an L²-bounded nonnegative martingale and converges almost surely and in L² to W with mean1 and variance1/24. W>0 almost surely: the branching fixed-point identity W=(sum_{i=1}^B W_i)/4 implies Pr(W=0)=E[Pr(W=0)^B], where B>=3, so the probability is zero or one; mean1 excludes one. Consequently I_h/4^h→(2/3)W almost surely (sum of weighted previous W_j, geometric tails, or the displayed identity and the convergent sequence).

More strongly the centered mismatch divided by 2^h converges jointly with W to sqrt(2W/27) G, G standard normal independent of W. This is not an ordinary single Gaussian unless one conditions on the random limiting genealogy.
Proof: split at generation k=floor(3h/4). The early martingale sum divided by 2^h goes to zero in L², since variance is (4^k−1)/6. Conditional on generation k, each of Z_k descendant trees contributes an independent centered copy of the remaining martingale difference sum of height L=h-k, variance (4^L−1)/6. Each copy is bounded in absolute value by Σ_{j<L}5^j=O(5^L) (each node's centered offspring <=1), which is o(2^h). Conditional total normalized variance is (Z_k/4^k)(1−4^-L)/6→W/6. For the independent centered bounded array, Taylor expansion of characteristic functions gives the conditional limit exp(-t²W/12): total cubic remainders bounded by maximal normalized summand times total variance, tending to zero. Multiply by −2/3 for the mismatch. Joint convergence follows by multiplying conditional characteristic functions by bounded functions of W_k and using W_k→W. This also proves the stated mixture without any independence assumption between actual arithmetic sources.

## Replay
Enumerated joint PGF coefficient states through depth 4: 3,27,691,19,877 distinct (terminal degree,internal node count) pairs. Checked all first and second moments from the polynomial expansion against formulas (floating tolerance <1e-7). At depth 4, mean degree256, expected information170, degree variance2720, mismatch variance170/9. All agree. Analytic limit does not rely on finite replay.

## Archive connections
- [Branching thinning and convex order](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/cauchy-ordered-017-crypto199-branching-thinning-convex-order.md): variability remains after matching mean local branching.
- [Recursive majority spectral tail](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/erdos-crypto-cycle-000197-majority-spectral-branching-tail.md): compare different offspring laws via the mixed-normal mismatch rather than only degree expectation.
- [Erdős600 double-tree third-order entropy](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/euler-erdos600-exact-double-tree-entropy-third-order.md): entropy of a hierarchical support retains the internal branch count; the terminal number alone hides fluctuations.
The 27,64,125 and42 connection is exact in this Boolean tree family only, not a general statement about Rule30, Collatz, or complexity hardness.
