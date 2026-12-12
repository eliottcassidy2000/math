# Exact finite quartic decoding cannot certify polynomial-hierarchy noncollapse

**Scope.** The conjecture is the ordinary unrelativized assertion that no finite level captures all of PH, equivalently that the successive levels are always strict. It remains open. [Rossman–Servedio–Tan](https://arxiv.org/abs/1504.03398) instead prove that PH is infinite relative to a random oracle with probability one. Their projections both fix and identify variables in biased blocks. Composing the projections and filling the remaining variables recovers a uniform input; a switching lemma shrinks lower-depth approximators to decision trees while leaving a balanced structured Sipser target. The resulting correlation bound yields a separation at each depth, then the random-oracle theorem. This is stronger than pointing to an example of alternation, and weaker than settling ordinary PH.

## Two regimes in the same exact observation chart

For any language oracle \(A\), take a countable labeled tournament with anchors \(a,b,c\) and leaves \(v_x\) named by binary strings \(x\). Fix \(a\to b\to c\), all \(v_x\to a\), and \(b\to v_x\); fix the remaining anchor arc and all leaf–leaf edges by a computable orientation. Only the spokes \(cv_x\) vary, with directed sign \(s(c,v_x)=(-1)^{A(x)}\). The quartic sign of \(a,b,c,v_x,a\) reads exactly \((-1)^{A(x)}\). It is invariant under switching at a vertex (two factors change) and under taking the converse (four factors change). Arbitrary directed-edge queries or named four-cycle queries use at most four calls to \(A\); the displayed read recovers \(A(x)\) by one query. These are polynomial-time oracle reductions with named inputs. They do not require materializing the \(2^n\) leaves at length \(n\).

Now fix **any finite marked chart** in this family, equivalently any finite assignment to some \(A(x)\). It has both extensions:

* Finitely alter TQBF to respect those bits. Relative to that oracle, P already equals PSPACE; finitely many exceptions can be hardcoded. Evaluating any bounded polynomial-time alternation relative to such an oracle stays in PSPACE by depth-first computation, so PH collapses to its deterministic level.
* Condition an iid random oracle on the same finitely many bits. This event has positive probability, so the probability-one [random-oracle noncollapse theorem](https://arxiv.org/abs/1504.03398) remains true on it.

Therefore no single finite marked chart or finite adaptive transcript of these reads can certify which oracle regime is present. This is a precise black-box limit on exporting reconstruction to noncollapse, not a lower bound against every possible proof technique and not an unmarked A000568 statement.

## All finite losses are visible

A simple four-cycle visits \(c\) at most once, so after removing fixed signs its bit is a constant, \(A(x)\), or \(A(x)\oplus A(y)\). Draw a graph with the observed leaves and a ground vertex: single-bit reads go to ground, pair reads join leaves. The linear read kernel over \(\mathbf F_2\) is a freely chosen simultaneous complement on each component not meeting ground. Thus recovering \(m\) bits requires at least \(m\) reads; the designated four-cycles meet that limit, and any suitable spanning tree also does. This is the same exact cut-code mechanism as the archive's [rooted quartic sign recovery](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) and [sparse exactly-one-mark code](https://github.com/eliottcassidy2000/math/commit/77f1bc4f647b6c3cd2e7142379defa146e0e2fbd), but it preserves the input oracle rather than imposing a proof-complexity separation.

**Decisive next test.** A proposed tournament-to-PH reduction must name the structural restriction or algebraic operation unavailable in this oracle family, and independently justify why it changes ordinary unrelativized computation. Recoverability of every sampled bit cannot be that operation.
