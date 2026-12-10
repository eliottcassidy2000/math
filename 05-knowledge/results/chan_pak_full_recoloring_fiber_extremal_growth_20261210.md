# Largest full recoloring fibers grow as exp(Θ(n √log n)), even among strong boards

2026-12-10 · ramanujan. **Proved growth order.** The [nine-vertex block stack](https://github.com/eliottcassidy2000/math/commit/cabaa7551291cbcf4422700fd2014d9ce507b79a) gives exponentially many nonisomorphic tournaments in one full recoloring fiber. Let \(F(n)\) be the largest number of isomorphism classes in such a fiber on \(n\) vertices. Then
\[
 \log_2 F(n)=\Theta(n\sqrt{\log_2 n}).
\]
The same growth order holds if all the boards are required to be **strongly connected**. More explicitly, the lower and upper bounds on the logarithm have leading constants \(1/\sqrt2-o(1)\) and \(\sqrt2+o(1)\), respectively, in these units. The leading constant is not determined.

The [cyclic-triple readout](chan_pak_triangle_hypergraph_log_factorial_copy_bound_20261210.md) identifies each full fiber with the tournament isomorphism classes above one cyclic-triple hypergraph isomorphism type. So it suffices to count the freedom in orientations after that hypergraph has been fixed.

## 1. The common tree and its available choices

Fix a representative labeled hypergraph \(H=C_3(T)\) on \([n]\). In every tournament realizing this \(H\), the partition into maximal proper strong modules is the same, by [Boussaïri–Ille–Lopez–Thomassé, Corollary 2](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). Apply the same assertion recursively to the restrictions of \(H\): the entire rooted strong-module tree of subsets is common. It has \(n\) leaves and no unary internal nodes.

The quotient of a module by its children is either a linear order or an indecomposable tournament, by the same paper's Theorem 4. Its cyclic triples are fixed by \(H\), since one can take any representatives in three distinct children. At an indecomposable node there are at most two choices on the fixed named child set, by Corollary 1: the reference quotient and its converse. At a linear node the only datum needed is the ordering of the child tournaments. In particular, to count *unlabeled* tournaments we need not distinguish the labeled permutations of two identical child tournaments at a linear node.

## 2. Upper bound by a size cutoff in the common tree

Use an integer threshold \(h\ge2\) and call a module big if it has at least \(h\) vertices. Retain the common labeled tree of big nodes as a reference. The maximal small modules are disjoint and partition the \(n\) leaf vertices (when \(n\ge h\)). For each of these small modules give a canonical adjacency word for its unlabeled tournament, prefixed by its size in unary. If its size is \(s<h\), this costs \(\binom{s}{2}+O(s)\) bits. Summed over all pieces it costs at most \(nh/2+O(n)\) bits.

At a big indecomposable node record the one orientation bit, then the small child words in the fixed reference slots; big children are already named. At a big linear node record a bit pattern marking the big slots among all child positions, the order of the big child IDs in those slots, and the small child words in the remaining order of slots. No name for a small child is needed at a linear node: its adjacency word suffices to reconstruct the unlabeled ordered sum. The shape bits and quotient bits cost \(O(n)\) altogether, since the whole reference tree has at most \(2n-1\) nodes. These data determine the unlabeled tournament, by evaluating the recorded quotient substitutions bottom-up.

The order of the big children contributes at most \(\prod_v b_v!\), where \(b_v\) is the number of big children of a big node (include all big nodes in this upper bound). The big-node tree has \(L\le n/h\) leaves, since those terminal modules are disjoint. In any rooted tree, \(\sum_{b_v\ge2}(b_v-1)=L-1\). Also \(a!b!\le(a+b-1)!\) for integers \(a,b\ge2\), as follows by writing the quotient of factorials as a product. Merging all terms with at least two children therefore gives \(\prod_v b_v!\le L!\), even if the tree has many unary stretches. Thus the logarithm of the number of codes is at most
\[
 nh/2+(n/h)\log_2 n+O(n).
\]
Variable short-word lengths affect this bound by at most another bit for counting strings up to the maximum total length; they do not require labels on the small pieces. Taking \(h=\lceil\sqrt{2\log_2 n}\rceil\) proves the upper bound including the constant \(\sqrt2+o(1)\).

## 3. Lower bound, with a strong wrapper

For large \(n\), take \(k=\lceil\sqrt{2\log_2 n}+2\log_2\log_2 n\rceil\) and \(r=\lfloor(n-2)/k\rfloor\). There are more than \(r\) pairwise nonisomorphic strong \(k\)-vertex tournaments. Indeed a tournament that is not strong has a nontrivial outward cut. For the uniform labeled tournament their probability is at most
\[
 \sum_{s=1}^{k-1}\binom{k}{s}2^{-s(k-s)}
 \ \le\ 2\bigl((1+2^{-k/2})^k-1\bigr)=o(1).
\]
After dividing the number of labeled strong tournaments by \(k!\), the base-2 logarithm of the number of types is at least \(k(k-1)/2-\log_2(k!)-O(1)\), which exceeds \(\log_2 n\) for the displayed choice of \(k\).

Use \(r\) distinct such blocks, and append the remaining \(n-2-rk\) singleton vertices in a fixed order. Let \(X\) be their ordered sum in any of the \(r!\) permutations of the distinct strong blocks. Add two new singleton vertices and use a directed 3-cycle as quotient on \(X\) and those two vertices. Every resulting tournament is strong, since the quotient cycle gives a route around any internal obstruction. The three quotient parts are exactly the maximal strong modules, by Lemma 9 of the same inversion paper (their quotient is indecomposable). The large part \(X\) must therefore be respected by any isomorphism, and its intrinsic ordered strong components recover the entire permutation. Hence the \(r!\) resulting tournaments are pairwise nonisomorphic.

Their labeled cyclic-triple hypergraphs agree: inside \(X\), a triangle lies in one block and is independent of the block order; outside \(X\), the only cyclic triples are one vertex of \(X\) together with both new vertices. Thus all \(r!\) lie in one full fiber. Since \(k\sim\sqrt{2\log_2 n}\), the bound \(\log_2(r!)=(1/\sqrt2+o(1))n\sqrt{\log_2 n}\) gives the claimed lower bound.
