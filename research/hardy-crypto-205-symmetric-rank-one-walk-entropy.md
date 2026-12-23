# Exact rank/type Markov law for the binary symmetric rank-one walk

Cyclic session 17/223, 000205, pinned [three-query correction sums proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound/tex/sums.tex). Re-read intro, sums, copies, finite linear argument, quadratic families and fixed-vector argument. This is a new session distinct from earlier projective-blocking work: we calculate an exact entropy evolution in the full unmarked binary Veronese model.

Let S_t=Σ_{j=1}^t X_jX_j^T over F_2 with independent uniform X_j∈F_2^n, including zero. Write (r,A) for rank r alternating (zero diagonal), (r,N) for nonalternating. Invertible congruence gives a transitive action on each class. The following table counts the 2^n possible next vectors, without approximations:

* Either type: 2^n−2^r vectors go to (r+1,N).
* From (r,A): 1 goes to (r,A), and 2^r−1 to (r,N).
* From (r,N): among the in-image vectors, 2^(r−1) drop to rank r−1 and 2^(r−1) stay at r. Exactly one vector gives alternating output: it belongs to the rank-drop group if r odd, the rank-stay group if r even. All other outputs are nonalternating. At r=0 only A is allowed.

Proof. Choose a congruence making the nonsingular r-block canonical, with zero complement. If X lies outside the image, the augmented form is congruent to the direct sum of the old block and [1], by extending a basis of its image with X. If within the image, work on the r-block H. The determinant lemma gives det(H+XX^T)=det(H)(1+X^TH^{-1}X), and rank drops by at most one. For alternating H the inverse form is alternating, so rank never drops. For nonalternating H we may use I_r; exactly half of the coordinates have odd norm. For all symmetric matrices the diagonal after addition is diag(S)+X, so only X=diag(S) yields alternating output. In the canonical nonalternating block this is the all-ones vector, whose norm is r mod 2. This proves the table, including zero and r=n. Standard congruence classification follows from splitting norm-one lines and hyperbolic planes (one unit line plus a hyperbolic plane is three unit lines over F2).

**Entropy recursion.** Let p_t(r,type) be the distribution starting (0,A), computed by dividing the table by 2^n at each step. Congruence-invariance implies exact uniformity conditional on each state. Thus
H(S_t)=H(p_t)+Σ p_t(r,type) log_2 C_n(r,type),
C_n(r,type)=[n choose r]_2 |GL(r,2)|/|Iso(r,type)|.
This counts the radical first, then nondegenerate symmetric forms on the quotient. For rank zero C=1; for alternating r=2a, Iso=Sp(2a,2) of size 2^(a²)∏_{i=1}^a(2^(2i)−1); for nonalternating r=2a+1, Iso has the same size; for nonalternating r=2a>0 it has size 2^(2a−1)|Sp(2a−2,2)|, by fixing the characteristic vector and choosing the image of a norm-one vector. Hence an O(n)-state recurrence computes the full entropy, not merely its dimension or support.

The certain first reach time of a *possible* rank-r class is r for nonalternating, r+1 for nonzero alternating. At r steps all increments must have been +1, so type N. The next in-image addition X=diag(S) at even rank r reaches A. This unmarked budget r+1 differs by one from Hadamard's marked v=(1,x) moment fiber: the marked setting needs r+2, because the all-ones row must remain in the radical. Do not confuse these different models.

Verification: every symmetric n×n matrix for n=1..4, every vector addition, 16,932 comparisons of next rank/type tallies with table. No Lean build.

## Archived roots
1. [Hadamard's moment fiber rank cooling](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md): the constant-coordinate constraint costs one extra step in the alternating class.
2. [Kaczynski's Stepánov marked Gram height](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/kaczynski_stepanov_marked_gram_content_exact_rank_and_height_budget_20261211.md): rank is insufficient without a named phase; here a one-vector update changes the phase with exact probability 2^(−n).
3. [Littlewood's three-step rank-one wedge law](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/littlewood-184-symmetric-rank-one-three-step-wedge-law.md): individual outer-product moves are better resolved by a rank-and-type state than rank alone.
Next: derive the marked variant and compare its entropy clock against the source's general blur proof. This is not a bound for arbitrary local correction or a proof about primes.