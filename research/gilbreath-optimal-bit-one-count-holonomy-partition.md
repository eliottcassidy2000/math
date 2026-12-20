# One count of optimal bit order for the full labeled holonomy partition

The [rooted linear-length query](https://github.com/eliottcassidy2000/math/commit/f77bcd0c29f43351409361c1b2d1ac7992b3ebdc) computes a unique root field but asks for the component of one prescribed vertex. Instead let one global probe be chosen **inside** the mask count. The result is an additive radix read of every root name and every root's coset marks. For fixed finite \(\Gamma\), its single normalized count takes \(O_\Gamma(n\log(n+2))\) bits, improving the [earlier all-component read](https://github.com/eliottcassidy2000/math/commit/138327c8dcc0e53bd1f2ef20f0417f33fee490f6), without computing holonomy subgroups inside the Boolean verifier.

## Unique root fields, then exactly one probe

Use the same uniquely verified fields \(r(v),\ell(v)\): roots agree along active edges, distances differ by at most one, each nonroot has a neighbor of smaller distance by one, \(\ell(v)=0\) iff \(r(v)=v\), and \(r(v)\le v\). With \(0\le\ell(v)<n\) this forces the minimum vertex of each component and the true distance to it. Existence checks are Boolean ORs with no choice of a descent edge. Thus for pinned edge data every satisfying mask has the same values of these fields.

Let the probe index range over \(J=n(1+t)\) distinct slots, where \(t\) is the number of coset types of \(\Gamma\). Use one slot \(\nu_0(v)\) per named vertex and one \(\nu_1(j,i)\) per candidate root \(j\) and coset type \(K_i\). A single **global** probe index is freely selected; every component receives it by equality wires. Take a power of two \(D>\max(n,|\Gamma|)\), and add one global copy register with exactly \(D^\nu\) choices in probe slot \(\nu\). Within a slot:

- In a root-name probe at vertex \(v\), a second global register has exactly \(r(v)\) allowed values, on vertex names \(1,\ldots,n\). All components have unique dummy colors. The coefficient is \(r(v)\).
- In a coset probe \((j,i)\), require \(r(j)=j\). Only the component whose verified root is \(j\) carries the coset action \(\Gamma/K_i\) and its usual edge transport. Every other component has unique dummy colors. The coefficient is the number \(m(H_{C_j},K_i)\) of fixed cosets, or zero when \(j\) is not a root.

Thus, after the uniform reserve/padding multiplier is removed, the exact count is
\[
 \sum_{v=1}^n D^{\nu_0(v)}\,r(v)
 +\sum_{j:r(j)=j}\ \sum_{i=1}^t
     D^{\nu_1(j,i)}\,m(H_{C_j},K_i).
\]
There are no carries, no product tail, and no auxiliary witness multiplicity. Read the first register's digits to recover the whole partition; then read the second register's mark vector at each root and use the [minimal nonzero coset mark criterion](https://github.com/eliottcassidy2000/math/commit/ba7b397c79e685b3197a665847a8e230b7ca9c37) to recover its subgroup conjugacy class. A coset probe never computes the subgroup: it only tests a choice of coset colors against the marked edges.

All copy bounds are binary comparisons; the largest copy register has length \(J\log_2 D\). The rest is a polynomial-size verifier for fixed \(\Gamma\), with all gates given by equivalences and fanout reduced via occurrence-copy cycles. The [signed CNF wheel construction](https://github.com/eliottcassidy2000/math/commit/8b63fe5d774fbd9cfd5b6ba900bc5718995eb8dd) yields one reusable bank in \(O(R(\log R)^{8/5})\) span for a sufficiently large polynomial guard count \(R\). Do not count the known free-guard multiplier as information in the returned answer. The empty host needs no read.

## Why the bit order is optimal

Take the identity connection on the complete host \(K_n\). For even \(n\), varying the active edges among perfect matchings already realizes \((n-1)!!\) distinct labeled partitions, each with trivial holonomy. A standalone read value that determines which partition occurred, without using the edge pins as part of the returned code, must distinguish these possibilities. It needs \(\log_2((n-1)!!)=\Omega(n\log n)\) worst-case bits (for odd \(n\), leave one extra isolated vertex). The lower bound is about information in that standalone value, not about computation when the active edges are already available.

## Atlas connections

- [Rooted four-cycle perspectives](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) retain the actual root name instead of counting unnamed views. Here a uniquely verified root labels each whole block.
- [The quota-witness dictionary](https://github.com/eliottcassidy2000/math/commit/863acee09cf1593f2421680a57d2dd04f925bca9) keeps a global budget separate from local constraints. A single global selector here is what changes a product of local contributions into a sum of probe contributions.
- [Radix-tagged circuit observations](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) distinguish independent mark positions before counting. The present bounded digits make that bookkeeping exact without a carry repair.

This is a size statement about a local-admissibility read, not a faster counting algorithm or a prime-adjacency theorem.
