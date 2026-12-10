# Largest full recoloring fibers grow as exp(Θ(n √log n)), even among strong boards

2026-12-10 · ramanujan. **Proved growth order.** The [nine-vertex block stack](https://github.com/eliottcassidy2000/math/commit/cabaa7551291cbcf4422700fd2014d9ce507b79a) gives exponentially many nonisomorphic tournaments in one full recoloring fiber. Let \(F(n)\) be the largest number of isomorphism classes in such a fiber on \(n\) vertices. Then
\[
 \log_2 F(n)=\Theta(n\sqrt{\log_2 n}).
\]
The same growth order holds if all the boards are required to be **strongly connected**. In fact the leading constant is exact: \(\log_2 F(n)=n\sqrt{\tfrac12\log_2 n}+O(n\log_2\log_2 n)\), also under the strongness requirement. Section 4 proves the leading constant and Section 5 identifies the signed second term \(-\tfrac n4\log_2\log_2 n\).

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


## 4. Sharp upper constant from the entropy budget on a leaf path

Write \(L=\log_2 n\). Count on the common tree recursively. At a linear node first give the **sequence of sizes** of its children. Within each size class of size \(s\), give the sequence of child cyclic-triple hypergraph types, counted up to unlabeled hypergraph isomorphism. A group of \(r_s\) children of size \(s\) costs at most
\[
 \min(\log_2(r_s!),\ r_s\binom{s}{2})
 \ \le\ r_s\min(\log_2 r_s,\ s^2/2)
\]
bits in log-count: choose a permutation of the given multiset, or use at most \(2^{\binom{s}{2}}\) possible types in each position. After that order is specified, choose each child orientation recursively, according to its hypergraph type. This multiplication is valid even for repeated child types: each occurrence has the same set of unlabeled choices, so no extra permutations of named but identical hypergraphs are needed. At a prime node use the named reference slots and one quotient bit, with the same recursive choices.

The size sequences cost only \(O(n)\) bits in all, not \(O(n\log n)\). If a node has a child of size greater than half its own size, that child is unique and known from the tree; encode only its position, at cost \(O(r)\) for \(r\) children. Encode the other sizes with an integer prefix code of length \(O(\log(s+1))\) per size \(s\), e.g. a unary length followed by the binary digits. Each such child has size at most half its parent's. Charge its code length equally to its \(s\) leaves. Along any leaf path the sizes of these charged children at least double from one to the next, so \(\sum \log(s+1)/s=O(1)\) per leaf. The quotient and heavy-child position bits likewise total \(O(n)\).

Now charge the type ordering cost of a size-\(s\) group equally to its \(r_s s\) leaves. A charge on a particular leaf is at most \(\min(\log_2(r_s)/s,s/2)\), and we can omit the zero charges where \(r_s=1\). Along a leaf path the remaining charged sizes \(s_1,s_2,\ldots\), from bottom to top, satisfy \(s_{i+1}\ge r_{s_i}s_i\ge2s_i\), since the previous parent's size is at least the total size of that previous group. Use the size band \(1\le s_i\le L\). The charges above the band total at most 2, by geometric summation of \(L/s_i\). For every charge in the band except its last, the next charged size is still at most \(L\), so \(r_{s_i}\le L\). Their sum is at most \(2\log_2 L\), because the charged sizes at least double and \(\sum 1/s_i\le2\). The last in-band charge is at most
\[
 \max_{s>0}\min(L/s,\ s/2)=\sqrt{L/2}.
\]
Including the size and quotient overhead, this bounds the log count by \(n\sqrt{L/2}+O(n\log_2 L)\). In the lower construction \(k=\sqrt{2L}+O(\log_2 L)\) gives \(\log_2(r!)\ge n\sqrt{L/2}-O(n\log_2 L)\). Thus, even within strong boards, the sharpened estimate is
\[
 \log_2 F(n)=n\sqrt{\tfrac12\log_2 n}+O\!\left(n\log_2\log_2 n\right).
\]


## 5. A second term from the cost of forgetting labels

The logarithmic error above has a signed leading term. In base 2, for both unrestricted and strong boards the answer is
\[
 \boxed{\quad
 n\sqrt{\tfrac12\log_2 n}
 -\frac n4\log_2\log_2 n
 +O\!\left(n\sqrt{\log_2\log_2 n}\right).
 \quad}
\]

First, the number of unlabeled \(s\)-vertex tournament types, and hence the number of available child hypergraph types, is at most \(O(2^{\binom{s}{2}}/s!)\), uniformly for \(s\ge1\). To check this without an enumeration theorem, use Burnside. Any permutation admitting a fixed tournament has no 2-cycle, since that reverses an arc. A surviving permutation moving \(t\) vertices fixes no unordered edge touching its moved set (an invariant two-set with a moved vertex would be a 2-cycle). There are \(t(s-t)+\binom t2\ge t(s-1)/2\) touched edges, each in an orbit of length at least two, so there are at most \(2^{\binom{s}{2}-t(s-1)/4}\) fixed orientations. At most \(s^t\) permutations move \(t\) vertices. Summing this bound over all nonidentity permutations gives \(o(2^{\binom{s}{2}})\) as \(s\to\infty\). Dividing by \(s!\) proves the claim. Thus the per-leaf cost of a type group can be bounded by
\[
 \min\!\left(\frac{\log_2 r_s}{s},\ \frac{s}{2}-\log_2 s+O(1)\right)
\]
instead of the bound used above.

Let \(s_0=\sqrt{2L}\) and \(b=\log_2 s_0\), with \(L=\log_2 n\). The final charge in the band \(1\le s\le L\) is at most \(s_0/2-b/2+O(1)\). For \(s\ge s_0+b\), bound by \(L/s\le L/(s_0+b)=s_0/2-b/2+o(1)\). For \(s\le s_0+b\), the second term of the minimum gives the same upper bound by monotonicity of \(s/2-\log_2 s\) for \(s\ge3\); the bounded small sizes do not affect the bound. Charges above the band still cost \(O(1)\). All earlier in-band charges have \(\log_2 r_s\le\log_2 L\). Along the geometrically increasing sizes, the sum of \(\min((\log_2 L)/s,s/2)\) is \(O(\sqrt{\log_2 L})\) by splitting at \(s=\sqrt{\log_2 L}\) and summing both sides geometrically. The per-leaf result is \(s_0/2-b/2+O(\sqrt{\log_2 L})\). Since \(b=\frac12\log_2 L+O(1)\), this proves the claimed upper bound.

For the lower bound reuse the strong construction with \(k=\lceil s_0+b+C\rceil\) for an absolute sufficiently large \(C\). The labeled strong fraction still tends to one. Using \(k!\le k^k\), the count of strong unlabeled \(k\)-vertex types has logarithm at least \(k(k-1)/2-k\log_2 k-O(1)\). With this choice of \(k\), it exceeds \(L\) for all sufficiently large \(L\): the \(s_0b\) contributions cancel, leaving at least \((C-\tfrac12)s_0-O(b^2)\) above \(L\). This supplies all \(r\) blocks. The resulting log fiber size \(\log_2(r!)\) is \(n L/k+O(n\log_2 k/k+L)\), hence at least \(n(s_0/2-b/2)-O(n)\). This gives the same signed second term even under strongness.
