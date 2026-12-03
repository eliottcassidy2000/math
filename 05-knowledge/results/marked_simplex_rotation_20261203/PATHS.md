# From a marked triangle to a critical activity

On the signed colored staircase, a surviving object is a subset of genuinely optional positions. Its polynomial is \((1+x)^h\). On a tournament a surviving object also has a path order. The following construction retains that order and quantifies exactly when arbitrarily many visits to the same labels can overwhelm the sparse scaling \(x=\lambda/h\). The existing transitive-inflation formula counts nonempty visits with surjections. We allow each individual site to be present or absent, and then group objects by the set of types they use. [Staircase cancellation](../colored_ferrers_recursion_20261203/RADIX.md) · [Prior surjection formula and single-site matching criterion](../septuple_two_edit_growth_20261202/GROWTH.md)

## Optional copies and the marked filter

Let \(Q\) be a nonempty tournament with adjacency matrix \(A\). Give each vertex type \(i\) a chain of \(h\ge1\) distinct labeled copies. Within a chain, direct edges in increasing order. Between chains, use the orientation in \(Q\). Define \(Z_h(Q;x)\) by summing over all subsets of the copies, weighting each of their directed Hamiltonian paths by \(x^{\#\text{selected copies}}\). The empty path has weight one. Define \(Z_h^*(Q;x)\) by requiring all types to occur, while the individual copies remain optional. Then
\[
 Z_h^*(Q;x)=\sum_{S\subseteq V(Q)}(-1)^{|V(Q)|-|S|} Z_h(Q[S];x).
\]
Indeed a path with type support \(U\) contributes once if \(U=V(Q)\) and zero otherwise. When \(h=1\), the result is \(H(Q)x^{|V(Q)|}\). A directed triangle gives \(3x^3\). A transitive \(q\)-vertex board gives \(x^q\), one path in sorted order.

**PROVED.** A path contracts uniquely to a word \(w\) of successive distinct types following the arcs of \(Q\). Write \(r_i(w)\) for the number of runs of type \(i\). Its total contribution is \(\prod_i B_{h,r_i}(x)\), where
\[
 B_{h,r}(x)=\sum_{s=0}^h {h\choose s}r!\left\{\!{s\atop r}\!\right\}x^s
  =\sum_{j=0}^r(-1)^{r-j}{r\choose j}(1+jx)^h .
\]
Choose the \(s\) labels, surject onto the \(r\) ordered runs, then sort each run internally. Take \(B_{h,0}=1\) and \(B_{h,r}=0\) for \(r>h\). For \(Z_h^*\) retain words visiting every type. The compression forgets which labels occupy each run; the surjections restore exactly those choices. Run contraction and walk transfer matrices are standard tools. [Run substitution in Flajolet–Sedgewick, Example III.24](https://algo.inria.fr/flajolet/Publications/book.pdf#page=221) · [Walk transfer in Ellzey–Wachs](https://math.miami.edu/~wachs/papers/smirnov.pdf#page=9)

A direct test for loss of independence is the cubic coefficient. Writing \(q=|V(Q)|\) and \(c_3(Q)\) for its number of cyclic triangles gives
\[
 [x^3]Z_h={qh\choose3}+2h^3c_3(Q).
\]
Every selected triple gives one path plus two more precisely if cyclic, and such a triple uses three distinct types. Measuring with separate activities for the three types identifies the actual cyclic triples. The scalar measurement keeps only their count.

## The threshold for repeated visits

**PROVED.** Fix real \(\lambda\ge0\), set \(x=\lambda/h\) and \(y=e^\lambda-1\). When \(y\rho(A)<1\),
\[
 \lim_{h\to\infty}Z_h(Q;\lambda/h)=1+y\,\mathbf1^\top(I-yA)^{-1}\mathbf1.
\]
A transitive board gives \((1+x)^{qh}\) at every \(h\) and hence \(e^{q\lambda}\) at sparse scaling. Every cyclic tournament has a finite critical activity \(\lambda_c=\log(1+1/\rho(A))\). If \(\lambda=\lambda_c\), let \(b\) be the number of strong components of \(Q\) having spectral radius \(\rho(A)\). Then
\[
 Z_h(Q;\lambda_c/h)=\Theta_Q(h^{b/2}).
\]
For each fixed \(\lambda>\lambda_c\), \(Z_h=\exp(\Theta_{Q,\lambda}(h))\). Both growth orders also hold with every type marked.

For the finite limit, \(B_{h,r}(\lambda/h)\to y^r\) for each fixed \(r\). There is domination at every \(h\): the exponential series assigning nonempty lists to the \(r\) runs gives \(y^r\) when the label depletion factor \((h)_{\underline{s}}/h^s\le1\) is omitted. Thus each word of length \(L\) costs at most \(y^L\). The word count is \(\mathbf1^\top A^{L-1}\mathbf1\), giving the convergent matrix series above.

For \(\lambda>0\), a more precise expression is
\[
 B_{h,r}(\lambda/h)=y^r\,\mathbb E\bigl[(h)_{\underline{S_r}}/h^{S_r}\bigr].
\]
Here \(S_r\) sums \(r\) independent positive integer variables with probability \(\lambda^s/(s!y)\) at \(s\ge1\). Set the falling-factorial ratio to zero for \(S_r>h\). This follows by expanding the exponential series over the \(r\) ordered run sizes. Its mean run size is \(\mu=\lambda e^\lambda/y\).

First take a single strongly connected cyclic component of \(m\) types. Its positive Perron eigenvector bounds \(\mathbf1^\top A^{L-1}\mathbf1\) above and below by fixed positive multiples of \(\rho^{L-1}\). At criticality each length therefore has total limiting weight bounded above and below. In the finite population, the depletion factor on a word is at most
\[
 \exp\bigl(-[L^2/m-L]/(2h)\bigr)
\]
because \(S_{r_i}\ge r_i\), \(\sum_i r_i=L\) and \(\log(1-u)\le-u\). Summing gives \(O(\sqrt h)\). For \(L\le\sqrt h\), the total number of labels over all runs is at most \(2\mu L\) with probability at least one half by Markov's inequality. On this event, for sufficiently large \(h\), the product of the depletion factors is at least \(\exp(-C_\lambda L^2/h)\), using \(\log(1-u)\ge-2u\) for \(0\le u\le1/2\). This gives the matching lower bound. If \(y\rho>1\), truncate each exponential series at a fixed \(K\) such that \(y_K=\sum_{s=1}^K\lambda^s/s!>1/\rho\). At length \(L=\lfloor\delta h\rfloor\) the retained contribution per word is at least \(y_K^L(1-K\delta)^{KL}\). Choose \(\delta>0\) so small that \(\rho y_K(1-K\delta)^K>1\). Hence the sum is exponentially large. An exponential upper bound follows by summing the per-word upper bounds through \(L\le mh\).

The strong components of a tournament are totally ordered, with every edge between components pointing forward. Every path is a concatenation in this order. Thus \(Z_h\) factors exactly over the components, proving the asserted exponents. Marking every type preserves the growth orders: if a path currently uses exactly type set \(S\), choose one of \(h\) copies for each missing type and insert them in a fixed type order. Each newcomer either fits at an end or fits between consecutive vertices at a change of comparison. Choose a deterministic such position. For fixed \(S\), deleting the added types recovers the input, and the added copies can be read from the output. Consequently
\[
   \left(\frac{\lambda}{1+\lambda}\right)^q Z_h(Q;\lambda/h)
     \ \le\ Z_h^*(Q;\lambda/h)\ \le\ Z_h(Q;\lambda/h).
\]
Indeed the weighted outputs dominate \(\lambda^{q-|S|}\) times the contribution of the input class, and summing the inverse factors over \(S\) gives the bound. Positive unequal activities admit the corresponding product of one factor per type.

## The three survivors at the critical scale

For a directed triangle every nonempty word follows a unique cyclic succession from its first type. Requiring all three types keeps precisely lengths \(L\ge3\). Hence at \(0\le\lambda<\log2\),
\[
 \lim Z_h^*(C_3;\lambda/h)=\frac{3(e^\lambda-1)^3}{2-e^\lambda},\qquad
 \lim Z_h(C_3;\lambda/h)=1+\frac{3(e^\lambda-1)}{2-e^\lambda}.
\]
The leading \(3\lambda^3\) in the marked series recovers the three Hamilton orders. Cyclic returns supply every higher word length. For a transitive triple the marked answer in the same limit is just \((e^\lambda-1)^3\).

**PROVED critical constant.** For every fixed real \(u\), take \(\lambda_h=\log2+u/\sqrt h\). For the directed triangle, each of \(Z_h,Z_h^*\), evaluated at \(\lambda_h/h\), divided by \(\sqrt h\) tends to
\[
 3\int_0^\infty\exp\!\left(2ut-\frac{(2\log2)^2}{6}t^2\right)dt .
\]
At \(u=0\) the constant is \(3\sqrt{6\pi}/(4\log2)\). Write \(L\sim t\sqrt h\), \(t>0\), and choose any one of the three words of length \(L\). Each type appears \(L/3+O(1)\) times. The run sizes above have uniformly bounded variances as \(\lambda_h\to\log2\). Hence by Chebyshev, each type uses \((2\log2)t\sqrt h/3+o_{\mathbb P}(\sqrt h)\) labels. For \(s=O(\sqrt h)\),
\[
 \log((h)_{\underline{s}}/h^s)=-s(s-1)/(2h)+O(s^3/h^2).
\]
The product of the three depletion factors therefore converges in probability to \(\exp(-(2\log2)^2t^2/6)\) and is bounded by one, giving convergence of means. The other multiplier \((e^{\lambda_h}-1)^L\to e^{2ut}\). The preceding Gaussian upper bound times \(\exp(C_uL/\sqrt h)\) gives an integrable majorant for the rescaled length sum. Applying dominated convergence to its step functions proves the integral. Discarding the first three lengths changes the result by \(O(1)\) before scaling. Any actual period-three orbit under a map gives this same model by orienting its three successor edges; the argument uses the orbit order alone and discards its numerical spacing.

The same sparse path experiment works on a simple directed orbit of any period \(m\ge2\) by keeping its successor arcs and giving each orbit state its own chain of optional copies. In period two both directions between the two types are present. There are \(m\) start choices at every positive word length, and marking every state retains exactly lengths \(L\ge m\). Hence the subcritical marked answer is \(my^m/(1-y)\), and the critical constant after division by \(\sqrt h\) is \(m\sqrt{m\pi/2}/(2\log2)\) by the same proof with each run count \(L/m+O(1)\). Disjoint orbits have additive nonempty path counts: the total is one plus the sum of their individual nonempty totals. A demand to mark *all* states across two disjoint orbits leaves zero paths. This is the precise failure of the insertion lower bound without tournament comparisons between the orbits.

## Why the regular boards appear

**PROVED.** For any cyclic tournament on \(q\) types,
\[
  \log\!\left(1+\frac{2}{q-1}\right)\le\lambda_c\le\log2 .
\]
The lower endpoint occurs exactly for regular tournaments. The upper endpoint occurs exactly when every nonsingleton strong component is a directed triangle. Thus among all tournaments at each odd order the regular boards used for the radix encoding have the *earliest* growth transition.

There is an exact squared-norm identity behind the lower bound. If \(v\ge0\) is any nonzero real Perron eigenvector of \(A\), then \(A+A^\top=J-I\) gives \(2\rho\sum v_i^2=(\sum v_i)^2-\sum v_i^2\), and hence
\[
  \frac{q-1}{2}-\rho(A)
   = \frac{\sum_{i<j}(v_i-v_j)^2}{2\sum_i v_i^2}.
\]
Equality at the regular bound forces a constant vector, equivalent to constant outdegree. The opposite inequality uses a nonsingleton strong component. Its row sums are at least one. At order at least four some outdegree exceeds one, so pairing the row sums with a positive left Perron vector gives spectral radius strictly above one. The cyclic triangle has radius one. This argument explains what the squared offsets measure here: the dispersion of a Perron eigenvector fixes its spectral deficit. Arbitrarily rotating its coordinates generally loses the nonnegative eigenvector and the tournament realizing them.

## Recovering the mixed-radix budget from optional path counts

**PROVED.** Let \(r_1,\ldots,r_k\) be any positive integer capacities. For each \(r=r_j\), orient the regular circular tournament on \(2r+1\) positions clockwise to the next \(r\) positions. Join these boards in a linear order, directing all between-board comparisons forward. Give every type in component \(j\) the sparse activity \(\log(1+t/r_j)/h\). For \(0\le t<1\) the limiting polynomial observable is the rational function
\[
 F(t)=\frac{P(t)}{(1-t)^k},\qquad
 P(t)=\prod_{j=1}^k\left[1+(1+1/r_j)t\right].
\]
There are \((2r+1)r^{L-1}\) words of each length \(L\ge1\) in the corresponding component, and the limiting weight is \((t/r)^L\). Summing and multiplying over components proves the formula. All components are strongly connected since the step of length one makes a directed cycle. Their separate activities hit criticality simultaneously at \(t=1\): the finite-population count then grows as \(\Theta(h^{k/2})\), even after requiring every vertex type.

The pole order recovers \(k\). The zeros of \(P\), with their multiplicities, recover all capacities as a multiset. In particular the sum has the compact readout
\[
 \sum_j r_j=-k-\frac{P'(-1)}{P(-1)} .
\]
Indeed the logarithmic derivative of each linear factor at \(-1\) is \(-1-r_j\). The evaluation at \(-1\) uses the recovered numerator polynomial, without evaluating the path model at a negative activity. The order of the component list cannot be recovered from this scalar observable.

For \(r_j=d/j\), with every \(1\le j\le k\) dividing \(d\), the left side is exactly the worst-case minimum piece count just below \(S_d(k+1)\). Thus that budget can be read from a path observable with a specified inverse. At \(d=420,k=7\) the component sizes are \(841,421,281,211,169,141,121\), totaling 2185. The logarithmic derivative gives **1089**, and marking all 2185 types still leaves the critical exponent \(7/2\). This board was constructed from the capacities. It retains their multiset and does not equate sorted decompositions to tournament orders. [Mixed-radix prefix theorem](../pollock_simplex_axis_20261203/README.md)

**FINITE-EXACT controls.** Run `python3 -B paths_check.py` here. Direct subset-and-endpoint dynamic programming agrees with the run formula for the two full polynomials at every labeled tournament on one through four types, with one and two copies per type (150 blowups). The cubic correction and the radix inverse pass. As a separate numerical check, the unmarked critical triangle ratios at \(h=64,256,1024\) are approximately 4.8971, 4.8006, 4.7499, with proved limit 4.6977. [Checker](paths_check.py)
