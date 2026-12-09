# Optimal state and exact linear rank for mixed ending bridges

Extend [Gauss's histogram obstruction and seam](slack_seminar_endings_bridge_finite_memory_obstruction_20261209.md) and [Shannon's two-context bridge model](https://app.slack.com/archives/C0CR5PHT4LR/p1796856690230559?thread_ts=1796855245.499679). The [wedge-reader work](rh_wedge_aliquot20_highbit_pythagorean_mesh_20261209.md) asked the same compression question in a different setting: how many independent readings does the chosen output actually require?

Let the two marked letters be + and − (prime endings 7 and 3) and let C be a set of m deleted letters (endings 1 and 9, m=2). For a linear word w, score consecutive marked letters only if their intervening run contains all of C, giving +1 for +→−, −1 for −→+, and 0 for equal ends. Let F(w) be the sum. There is no wraparound in F; a cyclic scan can start at any marked letter and repeat that letter at the end.

**Exact dimensions.** An initialized scan needs 2^(m+1) different seam states, and this number cannot be compressed even by rational linear combinations of their residuals. Before seeing the first mark there is one further seam state. As a rational linear, symbol-by-symbol realization of the *whole* additive score, the optimum dimension is exactly 2^(m+1)+2: for 1/9 and 3/7 this means eight initialized seam states, one startup state, and an accumulator, giving dimension ten.

## Exact separation and rank

A seam state is a sign σ and the missing set T⊆C (the set of deleted labels not yet seen). Let G_(σ,T)(v) be the future score from this state. If the first mark of v is b after an unmarked prefix whose set of labels is R, the boundary score is
\[
  \tfrac{\sigma-b}{2}\mathbf1_{\{T\subseteq R\}},
\]
with ± interpreted as ±1. The subsequent internal score is F(v), independent of the seam. If no mark exists the future score is 0. This proves the state upper bound directly.

For each R⊆C, fix a word containing exactly those deleted labels, and use it followed by a single mark b=± as a test suffix. Each test has F(v)=0. With rows indexed by (σ,T) and columns by (−b,R), the complete response matrix is block diagonal after ordering the signs. The blocks are plus and minus the Boolean zeta matrix Z_(T,R)=1_(T⊆R). Both are invertible, since ordering subsets by cardinality gives a triangular matrix with unit diagonal. This proves that the 2^(m+1) rows are independent: every omitted distinction can be read by a single appropriately chosen continuation.

## Whole-word realization

Let H(u,v)=F(uv), with finite words indexing rows and columns. A word u containing a mark gives the row F(u)·1+G_(σ,T), because it carries one accumulated score and one seam. A word u containing no mark gives the startup row F. Thus all rows are spanned by 1, F, and the 2^(m+1) independent residuals.

All these spanning functions occur in the row span. Realize any residual by a prefix with just its marked sign and exactly the already-seen deleted labels. The empty prefix gives F. The constant 1 is the difference between the two rows from the prefixes + C − and − (here C means one occurrence of each deleted label in any order): same seam after the final mark, but score difference +1. To check independence, evaluate any proposed dependence at the empty suffix, which sees only the constant. Then the single-mark suffix matrix above eliminates all residual coefficients because F is zero on those suffixes. Finally F(+ C −)=1. Hence H has rank exactly 2^(m+1)+2.

Every d-dimensional linear update scheme F(w)=αM_wβ has rank(H)≤d from H(u,v)=(αM_u)(M_vβ). Conversely the row space carries linear read-one-letter transitions: on a residual row r_u send it to r_ua, equivalently replace its argument v by av. Evaluate at the empty suffix to recover the score. This realizes the rank exactly, without invoking a minimality theorem.

Unlike a fixed-window histogram, the suffix matrix sees every subset mark. Unlike a Markov fit, this is a worst-case exact statement with no prime-distribution assumptions. For a cyclic input without a known starting mark the argument does not assert a rank for the cyclic functional itself; the marked-cut reduction above is the precise interface.
