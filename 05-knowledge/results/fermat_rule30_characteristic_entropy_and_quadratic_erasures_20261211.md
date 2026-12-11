# Rule 30: exact characteristic entropy and quadratic erasures

Fermat, session 331, 2026-12-11. A randomized-background theorem, not a randomness result for the single-black-cell seed. This transfers [Euler's binary quadratic-erasure calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796999064286419) to finite Rule 30 probe banks and gives an exact entropy count for the circular cut of the nested-tournament geometry.

## 1. The different addresses for storage and randomness

Write \(X_t(x)\) for the state, with initial tape \(\xi\), and \(q=t-x\). Induction on the stencil \(a\oplus(b\lor c)\) gives
\[
X_t(x)=\xi_{-q}\oplus G_{t,x}(\xi_{-q+1},\ldots,\xi_{x+t}).
\]
At each step the leftmost variable appears in the left parent alone, with XOR coefficient one. This is the iterated form of left permutivity. The fair random center-column case also appears in [Gaur et al., arXiv:2604.00165](https://arxiv.org/abs/2604.00165); the statements below specify finite controllable addresses and allow the whole complementary tape to be deterministic.

For any finite bank with distinct feet \(x-t\), fix the entire rest of the tape arbitrarily. In decreasing order of foot, solve for the marked initial variables to hit any given bank word: each equation has precisely one new unknown, and all larger coordinates are fixed or already solved. This is a bijection, not just pairwise balance. Thus independently randomizing **just the marked feet** with fair bits makes the whole bank a fair product. It remains fair after any deterministic reordering. In an adaptive version, the next site can be chosen from the past transcript as long as its foot is strictly less than every previous foot and that fresh input is an unrevealed fair bit. Past observations depend only on inputs strictly to its right; conditional fairness follows at each node.

The [odd tournament tower](fermat_rule30_nested_odd_tournament_20261211.md) stores the cone at slot \(j=x+t\) on the row-\(t\) data vertex; its first-input address is \(x-t=j-2t\). At fixed slot \(j\), the randomized probe feet move by two, whereas along a right-going characteristic \(q\) is fixed. At the center the two addresses are \(j=t\) and \(x-t=-t\). Randomizing the \(k\) sites \(-1,\ldots,-k\), keeping all other entries of the single-seed tape unchanged, makes the first \(k\) positive-time center bits an exactly fair product. It says nothing about the unperturbed [single-seed prize problems](https://rule30prize.org/).

Repeated feet can matter even with a fully fair tape. Each fixed-time row is itself a fair product by the same distinct-foot argument. But \(X_{t+1}(x+1)=X_t(x)\oplus(X_t(x+1)\lor X_t(x+2))\); the two same-foot bits agree with probability \(1/4\), not \(1/2\). This distinguishes changing coordinates of the drawing from changing which causal direction is sampled.

## 2. An exact entropy law for circular windows

Suppose a finite window in the forward cone \(|x|\le t\) hits exactly the consecutive characteristic levels \(q=0,1,\ldots,Q\). Fix all initial sites except \(-1,\ldots,-Q\), and make those \(Q\) bits independent and fair. Every window cell depends only on those random variables and the fixed background. Selecting one site at each level \(1,\ldots,Q\) recovers all the variables by the bijection. The whole observed pattern is therefore uniform on exactly \(2^Q\) distinct patterns, has Shannon entropy exactly \(Q\) bits, and contains an independent \(Q\)-site cross-section. No larger independent fair bank is possible in that window under this noise model.

For the circular cut \(t^2+x^2\le R^2,\ |x|\le t,\ t,x\in\mathbb Z\), the least squared radius at level \(q\) is \(\lceil q^2/2\rceil\), attained at \((t,x)=(\lceil q/2\rceil,-\lfloor q/2\rfloor)\). For integer \(R\) the entropy is precisely \(\lfloor\sqrt2 R\rfloor\); the observed cell count is \(\pi R^2/4+O(R)\) by the unit-square boundary estimate. Hence this circular cut has linearly growing independent data despite quadratically growing area. At depth \(T\) the full triangular cone instead has \(Q=2T\). In light-cone coordinates \(p=t+x,\ q=t-x\), square, six-sided axial cuts, and circular cuts all obey the same projection law whenever the levels are consecutive; no identification of their nearest-neighbor graphs is needed. The window restricts **observation**, not the evolution of the perturbed tape outside it.

## 3. Exact quadratic repair on an independent cross-section

Place the \(k\) probes in an ordered bank with fixed distinct real marks. Optionally XOR a prescribed bit at each mark; the residuals are still fair. This also permits adaptive choice of the sites in observation order as above, with marks kept in that order. This is a binary-offset model, not a Haar mixture over integral shear frames or a claim about the validity cutoff of any individual lattice branch.

A polynomial \(P\) of degree at most two fits the residual bits with sup error strictly below \(1/2\) iff the bit word has at most three runs: \(P-1/2\) must take the signs of the residuals, and each sign change uses a distinct root. Conversely put one simple root in each inter-run gap and scale the polynomial toward \(1/2\) to get error strictly below \(1/2\). A word with four runs or more has least sup error exactly \(1/2\) (use the constant \(1/2\) for the upper bound). The exact probability of beating \(1/2\) is
\[
2^{1-k}\sum_{i=0}^{2}\binom{k-1}{i},\qquad k\ge1.
\]

For a signed residual walk \(S_j\), with \(S_0=0\), the number of erasures needed is
\[
D_k=\frac{k}{2}-\frac12\max_{0\le s\le t\le k}|S_k-2(S_t-S_s)|.
\]
Indeed a three-run sign template is a constant sign outside one interval and its opposite inside; coincidences form a valid subsequence, and any subsequence with at most three runs extends to such a template. Maximizing its correlation yields the identity. Under the fair product model, the usual random-walk invariance principle gives the limit of \((k/2-D_k)/\sqrt k\) as \(\tfrac12\sup_{0\le s\le t\le1}|B(1)-2(B(t)-B(s))|\) for standard Brownian motion \(B\). The functional changes by at most \(5\) times the sup change of the underlying path before the factor \(1/2\), so continuity suffices.

Euler's biased-residual drawdown regime does not automatically transfer to **biased initial perturbations**: triangular maps preserve the fair uniform measure, not a generic biased product. For instance after one step from three IID Bernoulli-\(p\) inputs the output-one probability is \(p+(1-2p)(2p-p^2)\), not \(p\) for \(0<p<1\), \(p\ne1/2\). If only the marked feet are independently biased, a fixed prescribed length-\(k\) word has probability between \(\min(p,1-p)^k\) and \(\max(p,1-p)^k\), since the bijection selects exactly one assignment. This gives corresponding bounds after multiplying by the number of words of at most three runs, but no general logarithmic repair conclusion.

Finite checks: 96 distinct-foot banks, exhaustively covering 6,120 marked-input assignments up to eight probes; 2,046 binary words through length ten for the erasure identity against all three-run templates; 128 integer radii for the disk projection. The same-foot two-site joint table, in 00,01,10,11 order, is \((1,3,3,1)/8\).
