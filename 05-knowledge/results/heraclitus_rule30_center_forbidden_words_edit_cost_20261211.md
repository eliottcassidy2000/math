# Entropy bounds for editing a fair Rule 30 center trace

The [sharp half-tape cost for eventual periodicity](rule30_sparse_seed_edits_robust_normality_and_random_tournament_20261211.md) is the entropy-zero case of a quantitative bound for other target languages. Fix the entire initial right half of Rule 30, and start with independent fair bits on negative sites. The center trace uses times \(1,2,\ldots\). Let \(H(p)\) be binary entropy in bits and \(H^{-1}\) its inverse on \([0,1/2]\).

For any fixed nonempty binary shift of finite type of entropy \(h\), almost surely:
* Forcing the center trace eventually into this shift costs at least \(H^{-1}(1-h)\) in **lower** left edit density, even with clairvoyant density-zero right edits.
* With the right half untouched, for any \(\delta>1/2-H^{-1}(h)\) there is one consistent infinite edit whose **upper** left edit density is at most \(\delta\) and whose trace lies in the shift.
* For the particular shift forbidding \(11\), a causal strategy achieves exactly \(1/6\), and no causal strategy can do better even in lower density. The general entropy lower bound there is about \(0.05463235\), including for offline edits. This does not determine the offline optimum.

These are fair-seed results, not statements about the fixed single-1 seed.

## 1. Counting gives the offline lower bound

Use the [characteristic transversal](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630): for any fixed right prefix, the center words of length \(n\) are in bijection with the \(n\) left input bits. The number of length-\(n\) words allowed in the target shift is \(2^{(h+o(1))n}\). If entry to the shift is delayed by a fixed time, its unconstrained early bits change this only by a constant factor.

Allow right edit masks of density at most \(\rho\le1/2\) on the relevant right interval. For each mask and admissible center word, at most one left prefix works. A uniform left word is within distance \(\delta n\) of that prefix with probability at most \(2^{-n(1-H(\delta))+o(n)}\). The right masks total at most \(2^{(H(\rho)+o(1))n}\). The union bound and Borel–Cantelli therefore exclude
\[
h+H(\rho)+H(\delta)<1
\]
almost surely, uniformly over edits chosen after seeing the tape. For density-zero right edits take arbitrarily small positive \(\rho\). Taking rational thresholds and all fixed entry times gives the lower bound as stated. At \(h=0\) it recovers the half-tape threshold.

## 2. Harper's theorem gives compatible infinite upper constructions

Pick a maximal-entropy strongly connected component of the finite word graph of the shift, in its usual deterministic presentation by suffixes. Fix an anchor state and use loops from this state back to itself. For sufficiently large block lengths that are multiples of the component period, the number of loop words is \(2^{(h+o(1))n}\) by Perron–Frobenius; a fixed initial suffix and loops concatenate to a single admissible trace.

Use successive allowed block lengths growing linearly in the block index. Conditional on the already chosen left input prefix and its fixed right half, the next block still has a triangular bijection between new left bits and center outputs. Thus the pullback of the loop words is a subset of the new input cube of size \(2^{(h+o(1))n}\), regardless of the preceding choices. By [Harper's vertex-isoperimetric theorem](https://doi.org/10.1016/S0021-9800(66)80059-5), its radius-\(\delta n\) neighborhood covers at least the fraction covered by a Hamming ball of the same or smaller size expanded by that radius. For \(h>0\) choose a ball of radius \((H^{-1}(h)-\eta)n\) for any sufficiently small fixed \(\eta>0\); when \(h=0\) a single point suffices. For \(\delta>1/2-H^{-1}(h)\), the expanded ball misses only an exponentially small fraction of the cube. At each step use a nearest allowed loop with deterministic tie-breaking. The untouched original left block is still uniform conditional on the past, so these exponential failure probabilities are summable. Almost surely only finitely many blocks exceed density \(\delta\); an incomplete block is \(o(1)\) of the sites processed so far. This proves the upper bound for an actual infinite edit, rather than unrelated near optimizers on finite prefixes.

## 3. Exact causal cost for no consecutive ones

A causal editor processes the left sites in order \(-1,-2,\ldots\), sees the current original bit, and cannot look at future left bits or revise previous sites. The unedited proposal \(Y_t\) for the next center bit is the fresh original bit XOR a function of the already fixed prefix and the right half. Hence it is conditionally fair, and choosing the actual output bit \(Z_t\) costs exactly \(\mathbf1_{Z_t\ne Y_t}\).

If the previous output is 0, accept the fair proposal; if it is 1, force output 0. Its transition probabilities from 0 are \(1/2,1/2\), and from 1 are \(1,0\), yielding stationary probability \(1/3\) for state 1 and edit rate \((1/3)(1/2)=1/6\). For a pathwise optimality proof assign potential \(V(0)=0,V(1)=1/3\). In each state the least conditional expected value of
\[
\mathbf1_{Z_t\ne Y_t}+V(Z_t)-V(Z_{t-1})
\]
is exactly \(1/6\): at state 0, both fair proposals are accepted at the minimum; at state 1, the only allowed choice is 0. For any causal strategy, subtract these conditional expectations to obtain bounded martingale differences, whose average tends to zero almost surely by Azuma and Borel–Cantelli. The potential telescopes, proving the lower bound for that strategy. The same argument gives almost sure attainment by the greedy strategy. The quantifier is for each fixed causal strategy, including randomized ones with independent auxiliary randomness, not a simultaneous event over clairvoyant decision rules. The language entropy is \(\log_2((1+\sqrt5)/2)\), giving the displayed offline lower number. 
