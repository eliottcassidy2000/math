# Sharp entropy constant for entire recoloring fibers

December 10, 2026. Let \(F_{\rm str}(n)\) be the maximum number of nonisomorphic strong \(n\)-vertex tournaments in one full anonymous recoloring-moment fiber, and \(F(n)\) the unrestricted maximum. The sharp leading term in both cases is
\[
 \log_2 F_{\rm str}(n)\sim\log_2 F(n)\sim \frac1{\sqrt2}\,n\sqrt{\log_2 n}.
\]
This closes the factor two between the upper and lower constants of [Gauss's exact growth-scale result](https://github.com/eliottcassidy2000/math/commit/d983c1b3130c06560b497be0e76cdb258d613684). The lower bound is his factorial construction: permute pairwise nonisomorphic strong components of size \(\sqrt{2\log_2 n}+O(\log\log n)\) inside one vertex of a directed triangle. The proof below is the new matching upper bound.

## What is fixed across the fiber

The [full moment hierarchy recovers the cyclic-triple hypergraph](https://github.com/eliottcassidy2000/math/commit/63f79e1e872f3d8d94749f2e3ae6f8e867397bed). Fix a labeling of that common hypergraph. The [Boussaïri–Ille–Lopez–Thomassé cyclic-triple theorem and strong-interval decomposition](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) give a common rooted tree of maximal strong intervals. Each internal node has at least two children. Its quotient is either transitive (arrange the children in order) or indecomposable (at most two choices, converse to one another, at fixed child labels). A child is a module, so replacing its internal orientation by an isomorphic representative is harmless. All sizes and the tree itself are side information common to the fiber.

## Separate ordering by size from ordering within a size

For a transitive node choose once and for all a largest child as its heavy child. First encode the **size pattern** of the ordered children: mark the heavy child's position in \(\lceil\log_2 d\rceil\) bits for \(d\) children, then prefix-encode the ordered sizes of all other children in \(O(1+\log_2(s+1))\) bits for a size \(s\). This code does not specify the order of different children *of the same size*.

The total size-pattern cost over the entire common tree is \(O(n)\). The \(O(1)\) per child and \(\log_2 d\le d\) costs add to \(O(n)\) since there are no unary nodes. For the logarithmic sizes, distribute the cost of a nonheavy child of size \(s\) equally to its \(s\) leaves. Along any leaf-to-root chain, the sizes of nonheavy children grow at least by a factor two: the parent of each contains a heavy sibling at least as large, and the next such child contains that parent. Thus each leaf receives total at most a fixed constant, since \(\sum_{\ell\ge0}\log_2(2^\ell+1)/2^\ell<\infty\) and \(\log(1+s)/s\) decreases. Any pruned coding tree only lowers the cost.

Now take a same-size group of \(d_s\) children of size \(s\) at a transitive node of size \(N\). We can **either** give their full tournament bitstrings directly in the prescribed sequence of size-\(s\) slots, at cost \(d_s\binom s2\), and not recur inside them, **or** order those \(d_s\) known children by a permutation and recur individually. The second route costs at most \(d_s\log_2(N/s)+1\) permutation bits, since \(d_s\le N/s\), plus the recursive codes. Crucially no group pays both a raw bitstring cost and the recursive order cost. At each prime node only the one quotient bit is needed before recursing.

## Adaptive budget and exact leading constant

Let
\[
 G(N)=N g(N),\qquad
 g(N)=\sqrt{\tfrac12\log_2 N}+4\log_2(2+\log_2 N)+10 .
\]
Let \(L=\log_2 N\) and \(u_0=2g(N)\). A same-size group with \(s\le u_0\) uses the raw route, since \(\binom s2\le s g(N)\). A group with \(s>u_0\) satisfies
\[
 s\big(g(N)-g(s)\big)\ \ge\ \log_2(N/s).
\]
Indeed, writing \(\ell=\log_2 s\), the square-root term alone gives \((L-\ell)/[\sqrt2(\sqrt L+\sqrt\ell)]\) for the difference. It suffices that \(s\ge\sqrt{2L}+\sqrt{2\log_2 s}\). This holds at \(s=u_0\): we have \(u_0\le 30(L+2)\) and \(u_0-\sqrt{2L}=8\log_2(L+2)+20\ge\sqrt{2\log_2 u_0}\). It then holds for all larger \(s\), since \(s-\sqrt{2\log_2 s}\) is increasing for \(s\ge2\).

Use the recursive route for these large groups. For each child the charge for its share of the permutation and its recursive potential is at most \(\log_2(N/s)+G(s)\le s g(N)\). Since the children have total size \(N\), all nonoverhead local charges plus potentials of recursed children are at most \(G(N)\). At a prime node the sum of child potentials is likewise at most \(G(N)\) by monotonicity of \(g\). Sum these inequalities over all visited nodes; child potentials telescope with parent potentials. Add the \(O(n)\) size-order, rounding, and prime-quotient costs. This bounds the binary code length by \(G(n)+O(n)\), so uniformly over all common hypergraphs
\[
 \log_2 F(n)\le n\sqrt{\tfrac12\log_2 n}+O(n\log\log n).
\]
This matches the strong lower bound in leading constant. The key is the local raw-or-recursive decision within each size group. A single global cutoff charges both the raw entropy and the order entropy against essentially the same mass and misses the sharp constant.
