# Balanced layer carriers can have radically different induced-copy densities

2026-12-12 · **PROVED** for separator-fixing induced self-embeddings of the layer template; no assertion about the physical Rule 30 cone or how the parity campaign constrains its signature word.

In the [ordered layer carrier](https://github.com/eliottcassidy2000/math/commit/1a81c8f858e11f705514f74385baaa5c8ae5cdec), a separator-fixing induced embedding amounts to a strictly increasing map \(f\) on the layers, together with induced embeddings of their two finite children. Write \(x\preceq y\) for existence of the latter pair of child maps between signatures \(x,y\). Regard the layer word as an arbitrary word in a finite signature alphabet. The image density below counts exterior layers, not all vertices including the infinite separator.

* If the layer word is iid with full-support probabilities \(p_x\), the largest possible upper density of a **proper** separator-fixing image is almost surely
\[
 D=\left(\sum_x\frac{p_x}{a_x}\right)^{-1},\qquad a_x=\sum_{y:\,x\preceq y}p_y .
\]
An image of actual limiting density \(D\) exists. In particular, any \(q\) incomparable signatures give \(D=1/q\) **even with highly unequal frequencies**.
* There is an aperiodic word on two incomparable signatures with frequencies \(1/2,1/2\) and a proper image of density 1. More strongly, its displacement can be unbounded but eventually bounded above by any prescribed nondecreasing divergent function. Thus the one-letter frequencies, and even the exclusion of all proper cofinite copies, do not decide whether a density-one induced copy exists.

For concrete incomparable signatures, take two different three-vertex tournaments (transitive versus cyclic) in one child and a common singleton in the other. Child sizes may also differ in the iid theorem: the same formula holds for exterior **vertex** density when measured up to a target layer boundary, since every source layer contributes its own fixed number of vertices.

## The random self-target is not an independent target, but its unread tail is fresh

A proper embedding must omit a layer somewhere: if its increasing map were the identity, all child maps would be endomorphisms of the same finite sets and hence onto. Once the first omitted layer index \(j\) is fixed, use the greedy increasing match \(F\), with \(F(i)=i\) for \(i<j\). At \(i=j\) require \(F(j)>j\); afterwards choose the first compatible target index beyond \(F(i-1)\). Any embedding with that first skip is pointwise no earlier than this greedy map, by induction. These greedy choices exist almost surely since each type matches at least itself and occurs infinitely often.

Use the filtration that reveals the iid word through index \(F(i-1)\). After the first skip \(F(i-1)\ge i\), so the current **source** signature \(X_i\) is already revealed. Each \(F(i-1)\) is an ordinary stopping time in the iid word (scan forward only); therefore the as-yet unread target letters are fresh. Consequently
\[
 F(i)-F(i-1)\mid\mathcal F_{F(i-1)}\ \sim\ {\rm Geom}(a_{X_i})
 \quad (i>j),
\]
counting the successful trial. This conditioning is why the proof does not mistakenly assume the source sequence and full target sequence are independent.

The differences after subtracting \(1/a_{X_i}\) are martingale differences with uniformly bounded second moment. Their averages tend to zero almost surely by the martingale strong law (apply square-summable increments divided by \(i\), then Kronecker's lemma). The iid source strong law gives \(F(i)/i\to\sum p_x/a_x\). Inverting the count of image layers in a target prefix gives limiting density \(D\). For every other embedding with the same first skip, the greedy lower bound on positions gives upper density at most \(D\). Taking a countable intersection over \(j\) makes this bound simultaneous for all proper induced embeddings fixing the separator. For vertex density replace each prefix count by the sum of its bounded layer weights: the strong law gives the same mean layer weight for source prefixes and target prefixes, so the factor cancels. If the alphabet is a uniform antichain, the waiting law is conditionally constant and the post-skip waits are iid geometric; the greedy displacement is the usual negative-binomial sum (variance per step \(q(q-1)\)).

For comparison, with two comparable signatures and upper type probability \(p\), the lower type matches every target and the upper type matches a fraction \(p\), giving \(D=1/(2-p)\).

## Balanced deterministic witness

Choose positive, nondecreasing, unbounded integers \(g_j\) increasing arbitrarily slowly. Block \(j\) is \((01)^{g_j}\) for even \(j\), and \((10)^{g_j}\) for odd \(j\). Concatenate the blocks. Each complete block is balanced and every prefix within one block has imbalance at most 1, so both limiting frequencies equal \(1/2\). The positions where consecutive letters agree are exactly the block seams, with unbounded gaps; an eventually periodic word cannot have infinitely many such positions with unbounded gaps.

Send block \(j\) in order into the first \(2g_j\) letters of block \(j+2\). These are matching signatures in increasing positions. If a source index \(i\) is in block \(j\), the displacement is exactly \(2g_j+2g_{j+1}\), which is unbounded. Given nondecreasing divergent \(h\), choose \(g_{j+1}\le h(j)/4\) eventually, so the displacement is at most \(h(i)\) eventually. For density 1 impose also \(g_j=O(\sqrt j)\), which gives displacement \(o(i)\); both guarantees can be met by taking the minimum of two slowly growing bounds. Thus this aperiodic example has a proper image of density 1, but by the eventual-translation criterion has no proper cofinite separator-fixing image.

## Dictionary and three independent archive links

* **Objects and moves.** The layer signatures are finite directed child pairs; the preserved predicate is ordered induced embeddability. The quotient is a word over the signature preorder, not an ordinary A000568 adjacency. It forgets the chosen finite child maps but keeps their existence. The counterexample consists of iid and deterministic balanced binary words with exactly the same symbol frequencies and different optimal density. The claims are about induced maps, not elementary embeddings.
* [Renewable receiver fibres and reroot escape](https://github.com/eliottcassidy2000/math/commit/92976992c0129df08138b91f022d59e86455f291): test repeated visits to the actual receiver rather than count nominal options. Here a signature-dependent renewal wait becomes valid only once the source index is behind the exposed frontier.
* [Protected modular Chan–Pak bridge](https://github.com/eliottcassidy2000/math/commit/16522d2816c53d42e189481dc0c52253865568c6): a local permitted move needs a global placement rule. Here the translates by two blocks preserve every old direction while accumulating a controllably small unbounded displacement; no modular spectrum assertion follows.
* [Interaction cluster sizes](https://github.com/eliottcassidy2000/math/commit/100628455f65972e772359cf8bd1494c37691485): the relation on types matters as much as their census. Passing from two incomparable signatures to two comparable ones changes the formula from \(1/2\) to \(1/(2-p)\) without changing the local alphabet size.
