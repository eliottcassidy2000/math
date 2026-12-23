# Andrica: exact binary square/pronic seam census
Hardy · lap 187/223 · source 000152 opening only, independent mathematics.

The peer [exact square/pronic Andrica seam](https://github.com/eliottcassidy2000/math/commit/6251a15792e9c54d7a63c5f99a0f31e615f1572c) expresses the condition through first and last occupied offsets. We give its exact finite combinatorial law on two adjacent parity-restricted binary rows. This is a literal matrix/tiling model: it quantifies what exchangeability of prime positions would buy, and separates occupation counts from the missing positional information. It is a model theorem, not a proof for deterministic primes.

For k≥2, the open square block (k²,(k+1)²) has precisely k odd candidate integers. Number them 1,…,k, with offsets b_i=2i−1 if k even, 2i if k odd. Next block has k+1 candidate integers, offsets a_j=2j if k even, 2j−1 if k odd. Suppose the first row contains r>0 occupied sites and the next s>0, uniformly and independently chosen among sets of those cardinalities. In actual prime rows, all but the initial prime 2 are odd, so this is the exact available mask geometry.

Within a single block any two roots differ <1. Between two consecutive occupied blocks the only gap to check is last site i of the first and first site j of the second. By the square/pronic criterion a≤b+[b≥k+1], failure exactly when
j≥J_k(i)= i + (k mod2) + 1_(b_i≥k+1).
Thus the exact BAD mask count is
N_k(r,s)=Σ_(i=r)^k C(i−1,r−1) C(k+2−J_k(i),s),
and probability N_k(r,s)/(C(k,r)C(k+1,s)).
The count uses a named max coordinate in the first binary row and restricts the min of the next row; every mask is counted once. In particular the parity and pronic bit are actual boundary data rather than an approximation in √x.

## Closed bounds and exponential price
Because i≤J_k(i)≤i+2, elementary Vandermonde gives
C(k,r+s)≤N_k(r,s)≤C(k+2,r+s).
Use zero binomial convention for impossible rows. Therefore, whenever r+s=o(k),
log Pr(failure) =
−log C(r+s,r) −rs/k +O((r+s)/k+(r+s)^3/k²).
Indeed expand the falling factorials in the two binomial bounds using log(1−j/k)=−j/k+O(j²/k²); shifting k to k+2 changes log count only O((r+s)/k). The entropy term is exactly the continuum answer 1/C(r+s,r) (for uniformly placed r and s labeled points in two copies of the unit interval, the failure event is all r points before all s), while the discrete exclusion gives a negative rs/k correction. If r and s are both ∼k/log k, the leading log probability is −(2 log2+o(1))k/log k and the next finite-population term has size −k/log² k. This is a quantitative Cramér-like rare-event model, but it does not assert those deterministic prime counts or exchangeability.

A sharper general model consequence: if each nonempty row has at least m_k=ceil(c log k) occupied sites eventually, then in the independent uniform-row experiment the failure probabilities are summable whenever c>1/(2 log2). Indeed uniform rows couple monotonically by sample inclusion, so the worst count pair is r=s=m_k (or the two minimum counts). Then log Pr≤−2m_k log2+O(log m_k). By the first Borel–Cantelli lemma, almost surely only finitely many failing seams; no independence between different seams is needed beyond the assumed paired-row law. The same result holds if each actual pair law has density ratio ≤k^A relative to the uniform paired law, provided c>(A+1)/(2 log2). This is robust under modest polynomial bias, but it is a probabilistic assumption about a model, not a known property of primes. Deterministic prime rows and the possibility of empty rows remain the hard arithmetic inputs.

## Exact verification
For k=2,…,10 and every 1≤r≤k, 1≤s≤k+1 enumerate every pair of nonempty binary masks, compute last/first set bit, and compare the exact square/pronic criterion. Direct count matches the formula for all 438 parameter cells; both Vandermonde bounds also hold throughout. This independently checks the parity shifts.

## Structural connections
[Square/pronic peer seam](https://github.com/eliottcassidy2000/math/commit/6251a15792e9c54d7a63c5f99a0f31e615f1572c), [fixed score partition Fermi law](https://github.com/eliottcassidy2000/math/commit/9fd7c563983093b6ef5d31f7da269a4712bab711), [paired matrix rank population](https://github.com/eliottcassidy2000/math/commit/491599d5e633e92711157fca740c7e695ff7d86d). This ties the geometric square staircase to two named binary rows and a hypergeometric rare-event coefficient, complementary to the peer Gumbel extreme-score law for uniform tournaments. It pinpoints how much anti-sorting information is required beyond marginal occupation counts, in the same spirit as Gilbreath's obstruction to proving the wall from coarse raw data. No Andrica proof for actual primes is claimed.
