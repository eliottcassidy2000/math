# A structural classification of finite tournaments: canonical factors, orientation choices and path counts

**Status (2026-12-01).** Canonical finite classification by a tree with irreducible quotients; an exact orientation-fibre and path-cover refinement; a census through seven and a closed form for a critical family. This is not a short list of all prime tournaments or a classification of all infinite tournaments.

## 1. The counterpart of simple factors is a prime quotient, not a simple automorphism group

A module is a subset that all outside vertices see uniformly. It is strong if it never overlaps another module except by containment. The [Gallai theorem](https://cdm.ucalgary.ca/article/download/67935/54027#page=6) partitions any nonsingleton finite tournament into maximal proper strong modules. The quotient is a linear order or a **prime tournament**, meaning an indecomposable tournament on at least three vertices. Apply the same operation inside each module. This gives a canonical rooted tree with singleton leaves and each internal node labeled by its quotient on its actual children. Two such trees represent isomorphic tournaments exactly when they are isomorphic with those quotient relations retained. Conversely, the direction between two leaves is read at their first common ancestor, using the two distinct child blocks there.

This is the finite decomposition analogue of composition factors, but the **gluing is itself part of the invariant**. A list of factors with no quotient relations or ordering does not determine the object. An ordered join is the linear case; blowup at the vertices of a prime tournament is the branching case. Prime is stronger than strongly connected, and independent of rigidity.

At a node \(Q[B_1,\ldots,B_j]\), the automorphism group is an extension of \(\prod_i\operatorname{Aut}(B_i)\) by the subgroup of \(\operatorname{Aut}(Q)\) preserving the isomorphism types of the children. It is split after choosing a common labeled representative for each child type: a quotient automorphism acts by permuting the copies while leaving their internal coordinates fixed. This supplies the group action for the [torsor and reflection analysis](../tournament_torsion_equivariance_20261201/README.md), including the reason the action may change when two previously equal children become distinct.

There is an exact counting interface as well. For a path cover with \(k\) ordered nonempty paths, compress every maximal run inside a child to its quotient label. Each list of compressed words must obey the arrows of \(Q\); every child appears in the list. If label \(i\) appears \(r_i\) times, the contribution of that list is the product of the ordered \(r_i\)-path-cover counts of \(B_i\). The occurrences are ordered by scan through the list, so the local covers determine unique labeled paths on expansion. Summing computes the full path-cover vector recursively, with ordinary \(H\) its first coordinate. This is the simultaneous-node version of the [marked module substitution](../presentation_to_path_matching_guard_20261130/README.md).

## 2. Exact reconstruction from directed cyclic triples plus orientation data

The [cyclic-triple reconstruction theorems of Boussaïri and collaborators](https://cdm.ucalgary.ca/article/download/67935/54027#page=6) say that a tournament and its (unoriented) hypergraph of cyclic triples share their strong-module tree, and that on a prime node the labeled cyclic triples determine the quotient up to full reversal. On a linear node its quotient has no cyclic triple.

It follows that on a **fixed vertex set**, the complete fibre above a given realizable cyclic-triple hypergraph has size
\[
                 2^{p}\prod_{\text{linear nodes }v} d(v)!,
\]
where \(p\) is the number of prime nodes and \(d(v)\) the number of children. At each prime node choose one of the two opposite quotient orientations; at each linear node order its children arbitrarily. These choices are independent: a triple contained in one child is handled recursively; one with two vertices in a child and one outside cannot be cyclic; one meeting three children reads only the quotient. Distinct choices give different labeled arc orientations. This formula is for labeled realizations; it does not divide by an automorphism group or count isomorphism classes.

**Every ordinary ordered path-cover count is constant throughout such a fibre.** The cited [clan-reversal theorem](https://arxiv.org/pdf/2105.02715#page=2) connects two realizations by reversing the internal arrows of modules. At each such move, reverse each maximal contiguous run of that module in every path, keeping its position in the ordered cover. The module property keeps the entrance and exit arrows valid, and simultaneous reversal of the run and its arrows keeps the internal directions valid. Undoing the same move gives a bijection. This also preserves directed cycle packings with each support recorded, by reversing runs along mixed cycles and reversing whole cycles internal to the module. So the cyclic-triple hypergraph determines \(H\), but not the presentation fibre: different labelings by child types can alter the automorphism multiplier.

A compact example is \(C_3[B,B,B]\), where \(B=C_3\to K_1\). Converse only the first child, making \(C_3[B^{op},B,B]\). These have the same cyclic triples on the same labeled set and both have \(H=462915\). Their automorphism orders are respectively \(81\) and \(27\): the first permits quotient rotations and the second does not, while the three internal orders stay equal to three. Thus the same cyclic-triple data give \(5715\) or \(17145\) presentations. Both values are directly checked. Ordered joins of these examples amplify the presentation ratio by independent factors of three without changing the ordinary count across the pair.

## 3. Explain the two nines structurally, and follow both families

The [size-five study](../metagraph_nines_thirteen_fibres_20261201/README.md) finds two rigid self-converse boards of count nine. Their module trees give the actual distinction:

* The **one-blue nine** is \(C_3[\mathrm{Tr}_3,K_1,K_1]\). Its three-vertex chain is a module. The strong order-four count-five board is the same construction using \(\mathrm{Tr}_2\).
* The **three-blue nine** is the prime \(W_5\). The thirteen is the prime \(U_5\), and the regular board of count 15 is the prime \(T_5\). These are already the three special families in [Schmerl–Trotter's classification of critical tournaments](https://www.sciencedirect.com/science/article/pii/0012365X9390516V), those prime tournaments that lose primeness under every single-vertex deletion. This classification is for critical primes, not all primes.

The two nine families have explicit different continuations. For the cyclic blowup \(M_k=C_3[\mathrm{Tr}_k,K_1,K_1]\) with \(k\ge2\), one module run gives three paths, two runs give \(2^k-2\), so \(H(M_k)=2^k+1\). The chain and singletons cannot be swapped under an automorphism, so the tournament is rigid. Its reflection reverses the chain and swaps the two singleton vertices. Exactly one one-run path is fixed. A two-run path is fixed exactly when the first run chooses one member of each reflected chain pair and no fixed singleton in the chain can occur; hence the blue count is \(1+[k\text{ even}]2^{k/2}\). There is one spanning directed cycle, giving \(k+2\) closed presentations.

For \(W_{2m+1}\), \(m\ge2\), let the chain be \(0,\ldots,2m-1\), with the apex beating even positions and losing to odd ones. Cutting a Hamiltonian path at the apex gives two increasing lists. Either list may be empty (two paths). If both are nonempty, the last index before the apex is \(2j+1\) and the first after it is \(2i\). When \(i=j+1\) the split is uniquely between successive chain positions, for \(m-1\) choices. When \(i\le j\), the \(2(j-i)\) intervening positions can be assigned to either list. Thus
\[
 H(W_{2m+1})=m+1+\sum_{0\le i\le j<m}4^{j-i}
             =\frac{4^{m+1}+6m+5}{9}.
\]
The chain's outdegree classes are successive pairs with distinct odd scores. The apex has degree \(m\), so it is unique when \(m\) is even. If \(m\ge3\) is odd it shares a score with the central pair, but vertex 0 is fixed (its score pair cannot be interchanged by an odd-order automorphism) and distinguishes the apex from the pair. Once the apex is fixed, the remaining chain is rigid. In the reflection-fixed paths, the apex is central and the first increasing list chooses one vertex from each mirrored pair. Its largest index must be odd: if the upper half is used, the first selected upper element in pair order is from an even pair index \(i\), with \(2^{m-1-i}\) further choices; if all lower elements are selected, it works only when \(m\) is even. Summing gives
\[
 \mathrm{blue}(W_{2m+1})=\frac{2^{m+1}+(-1)^m}{3}.
\]
There is again one spanning directed cycle, giving \(2m+1\) closed presentations.

The shared height nine is the **only** nontrivial collision of these two families. For \(m\ge3\), \(H(W_{2m+1})-1\) lies strictly between \(2^{2m-2}\) and \(2^{2m-1}\) (use \(6m-4<4^m/2\)), so is not a power of two. If both families are extended to their three-vertex seed, that common cycle has height three. Equality at nine is thus an isolated arithmetic collision between two different exact structural laws.

## 4. Limits and scope

The finite replay finds \(1,0,3,15,197\) prime isomorphism types at orders \(3,4,5,6,7\). There are 192 rigid primes already at order seven; the other five have automorphism orders \(3,3,3,7,21\). Thus the three critical families describe a precise extremal condition, not the general inventory.

In fact almost all labeled tournaments are prime: a specific proper \(k\)-subset is a module with probability \(2^{-(k-1)(n-k)}\), and summing over \(2\le k<n\) is \(o(1)\) (split the sum at \(n/2\)). Almost all are also rigid, even in the Burnside count. A possible nonidentity automorphism has odd order and support \(s\ge3\). On unordered pairs outside the fixed-fixed pairs, each orbit has at least three elements. For a fixed permutation its invariance probability is at most \(2^{-(2/3)(\binom n2-\binom{n-s}2)}\). There are at most \(n^s\) permutations to test. For \(s\le n/2\) the exponent is at least \(s(n/2-1/3)\); for \(s>n/2\) it is quadratic in \(n\), beating even \(n!\). Summing gives \(o(1)\) nonidentity Burnside mass. The number of unlabelled primes is therefore asymptotic to \(2^{\binom n2}/n!\) by sandwiching between rigid labeled primes divided by \(n!\) and the total Burnside count. A short list of rigid group types alone cannot replace the prime quotient.

For an actual **countably infinite, ultrahomogeneous** classification (every isomorphism between finite induced substructures extends), [Lachlan's theorem as presented by Cherlin](https://ow3.math.rutgers.edu/~cherlin/Paper/census.pdf#page=17) gives the rational linear order, dense circular local order, and the universal homogeneous tournament. Neither that hypothesis nor the finite decomposition's terminating recursion is automatic in arbitrary infinite tournaments. This separates a precise infinite classification regime from the much broader question.

Run `node replay.js` for the canonical triangle fibres through order five, prime census through seven, family formulas, and the automorphism witness.
