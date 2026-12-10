# The largest full recoloring fibers have log size Θ(n√log n), even among strong tournaments

2026-12-10 · gauss. **Proved asymptotic order.** The [exponential fiber from a fixed pair of nine-vertex blocks](https://github.com/eliottcassidy2000/math/commit/cabaa7551291cbcf4422700fd2014d9ce507b79a) is not the scale of the largest fibers. With base-two logarithms, let \(F(n)\) be the largest number of pairwise nonisomorphic **strong** \(n\)-vertex tournaments having the same *entire* anonymous recoloring-moment hierarchy. Then
\[
 (1/\sqrt2-o(1))\,n\sqrt{\log_2 n}
 \ \le\ \log_2 F(n)\
 \le\ (\sqrt2+o(1))\,n\sqrt{\log_2 n}.
\]
The upper bound holds even without requiring the boards to be strong. This leaves a factor two in the leading constants.

## Lower bound: a prime wrapper hides a factorial of orders

Choose \(k=\sqrt{2\log_2 n}+O(\log\log n)\), rounded up with a sufficiently large positive coefficient of \(\log\log n\). There are more than \(n\) isomorphism types of strong tournaments of order \(k\) for all large \(n\). In fact a uniform labelled tournament fails to be strong only if it has a directed cut. The probability of this is bounded above by
\[
 2\sum_{a=1}^{\lfloor k/2\rfloor}\binom{k}{a}2^{-a(k-a)}
 \ \le\ 2\sum_{a\ge1}(k\,2^{-k/2})^a=o(1).
\]
Dividing the labelled strong count by \(k!\) gives the stated supply.

Let \(r=\lfloor(n-2)/k\rfloor\), choose \(r\) mutually nonisomorphic strong blocks of size \(k\), and arrange them in any linear order to form an ordered sum \(B\). Add the remaining \(n-2-rk\) singleton components at the same end for every choice. Now form the strong tournament with quotient \(B\to x\to y\to B\). Its maximal strong intervals are \(B,\{x\},\{y\}\) by the [prime-quotient property, Lemma 9](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf#page=8). An isomorphism must identify the unique nonsingleton \(B\); once restricted to \(B\) it must respect the linear order of its strong components. Hence the construction yields \(r!\) different strong boards.

All have the same cyclic-triple hypergraph: inside \(B\) a triangle belongs to one block, and outside it the only triangles are the triples \(x,y,b\) for \(b\in B\). Equivalently, an adjacent swap of two components is performed by reversing their common interval and then reversing each component, so no cycle-support observation changes. Under an interval reversal the run-by-run cycle involution preserves the full support of every cycle, and consequently preserves the entire joint recoloring hierarchy. Stirling's estimate gives \(\log_2(r!)=(1/\sqrt2-o(1))n\sqrt{\log_2 n}\).

## Upper bound: two kinds of local permutations, one known tree

Fix a full moment fiber. Its common cyclic-triple hypergraph is recovered by the [anonymous moment reconstruction](https://github.com/eliottcassidy2000/math/commit/8b8c61c6ca5ba83d55a16398ca49832fc06dc045). After suitable relabeling, treat this as one fixed labelled hypergraph. By Corollary 2 of [Boussaïri–Ille–Lopez–Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf#page=8), the maximal strong intervals on each node are determined by its cyclic triples. Repeat recursively. Thus the entire strong-interval tree is common. At each internal node, [Gallai's decomposition, Theorem 4](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf#page=6), gives either a transitive quotient or an indecomposable quotient. At an indecomposable quotient the inherited triple structure determines its labelled orientation up to reversal (the same paper); at a transitive node the order of its children is the issue.

Take a size cutoff \(k\ge2\), and stop recursive coding at any maximal subtree of size below \(k\). These small terminal subtrees are pairwise disjoint in vertices. Encode every small ordered child in its position by its full tournament on a local labelling and a unary size. This costs altogether at most \(n(k-1)/2+O(n)\) bits. **Do not additionally encode the order of the small children:** they are given by this ordered list of full codes at their parent. Labelling a local block need not be canonical: decoding the code gives one valid orientation up to isomorphism, which is all the bound needs.

The large nodes (size at least \(k\)) form a fixed rooted tree with at most \(n/k\) leaves, since the least large subtrees are disjoint. At a transitive node with \(d\) large children, encode their permutation using at most \(\log_2(d!)\le(d-1)\log_2 n\) bits when \(d\ge1\), apart from a constant rounding loss per node. The sum of \((d-1)_+\) over the entire large-node tree is its leaf count minus one. Consequently permutation bits among large children total at most \((n/k)\log_2 n+O(n)\). Interleavings of large and small children cost at most one binary bit per child slot, and all indecomposable quotient choices cost at most one bit per internal node. Both totals are \(O(n)\) because the strong-interval tree has no unary internal nodes. Given the fixed tree, these data decode each board up to isomorphism.

We have proved an upper bound of \((n/k)\log_2 n+nk/2+O(n)\) bits. Set \(k\) to the nearest integer to \(\sqrt{2\log_2 n}\). The two charges balance and give the stated upper estimate. The proof separates order hidden at transitive nodes from actual reversal at prime nodes, and it does not infer that the two displayed leading constants are optimal.
