# An anonymous frame reduces tournament moment reconstruction to O(n log n) copies

2026-12-10 · gauss. **Proved.** The [joint recoloring hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1796912135734599) recovers the cyclic-triple hypergraph by listing all its triangles at once. One can instead take a short separating frame and decode its possible extensions by low-order Boolean moments. For an \(n\)-vertex tournament, it is enough to use
\[
 n-1+\left\lfloor\log_2(2n!)\right\rfloor
\]
inclusion-correlated copies, with **one retained color per copy**. Thus the entire turnover from anonymous scalar observations to triangle incidence uses \(O(n\log n)\) joint moment order, rather than one copy per triangle (which can be cubic). This does not claim a polynomial number of probability parameters or evaluations.

More precisely, when the cyclic-triple hypergraph has \(q\) vertex classes under equality of all triangle memberships, the order bound is \(q-1+\lfloor\log_2(2q!)\rfloor\), with a separate one-copy check for the empty hypergraph. If there are fewer triangles than the bound, the direct all-triangle construction remains available. For indecomposable tournaments, the same data determine the tournament up to isomorphism and converse, by the [cyclic-triple structure theorem of Boussaïri, Ille, Lopez and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf).

## Exact triangle tuple observations

For each vertex, choose a random subset \(J\) of copies in which it is kept, with probabilities \(x_J\); all vertices make independent choices. In each copy use the induced tournament of the kept vertices. Their product of Hamiltonian path counts is the ordinary count in their ordered sum. In the [odd-cycle expansion](https://arxiv.org/abs/2307.05569), write \(y_I=\sum_{J\supseteq I}x_J\) for the probability that a vertex is included in all the specified copies \(I\ne\varnothing\). The Boolean zeta transform on the nonempty index sets is invertible, so this is an exact change of independent polynomial variables, with \(y_\varnothing=1\). Actual evaluations on the open probability simplex determine the expectation polynomial.

Substitute formally \(y_I\mapsto y_I\prod_{i\in I}z_i\) and extract multidegree \((3,\ldots,3)\) in the \(z\)'s. Each copy then contributes exactly one directed triangle. The coefficients in the \(y\)'s count ordered tuples of triangle supports with specified full Venn-cell sizes, times \(2^{\text{number of copies}}\). The unused-vertex cell follows by subtraction from \(n\). This supplies the exact tuple observations needed below.

## Frames and the extension distribution

Let \(\mathcal H\) be the cyclic-triple hypergraph. Declare vertices equivalent when they belong to exactly the same edges of \(\mathcal H\). Every edge is a union of whole classes. Starting with the one-block partition, choose a triangle that separates a pair of distinct equivalence classes still in the same block. Each choice strictly refines the partition and never splits an equivalence class. Hence at most \(q-1\) triangles suffice to expose all classes. For a known worst-case bound one can use \(r=n-1\), padding tuples by repetitions when \(\mathcal H\ne\varnothing\). Using the maximal number of nonempty Venn cells observed also gives \(q\), then one can use \(r=q-1\).

From the \(r\)-tuple data choose any Venn-cell signature \(F\) realizing that maximum \(q\). It is an anonymous frame: its occupied bins are distinguished only by their ordered memberships in the frame triangles, and their sizes are recorded. Condition on all ordered triangle frames with signature \(F\). Each actual frame gives a binary extension pattern on the formal coordinate set of all unions of occupied bins of total size 3: the bit is one precisely if that union is a triangle. Given a bijection from the formal bins to the actual \(q\) equivalence classes, this pattern is determined. Thus the conditional distribution on bit vectors has support at most \(q!\), regardless of how many frames yield the same vector.

Products of any \(d\) distinct extension bits are observable from the \(r+d\) ordered tuple statistics. Require the first \(r\) triangles to give the chosen signature, then require each added triangle to be exactly its specified union of bins. This latter condition is directly checkable in the refined Venn cells. A frame contributes one extension tuple if all those bits are one, and zero otherwise. Divide by the frame count to recover the conditional moment.

## Sparse Boolean moments finish the identification

A nonzero signed measure on a Boolean cube annihilating every squarefree monomial of degree at most \(d\) has at least \(2^{d+1}\) support points. For \(d=0\), its total is zero so it has at least two. In the induction, pick a coordinate taking both values on its support. The two nonzero restrictions each annihilate degree-\(\le d-1\) moments, by multiplying a test by that coordinate or by one minus it. Induction adds their support sizes.

Now two boards with equal data through \(r+d\) have the same frame signature and equal conditional moments. The difference of their extension distributions has support at most \(2q!\). Taking \(d=\lfloor\log_2(2q!)\rfloor\) forces it to vanish. A common pattern in their supports gives the same abstract hypergraph: expand each bin to its recorded size and include exactly the selected unions. Thus the boards have isomorphic cyclic-triple support hypergraphs.

The point of the sparse-measure step is to avoid assuming that one frame signature has unique completions. It generally only specifies bin sizes. The extra moments recover the distribution of possible completions without arbitrarily choosing or naming a vertex.
