# A maximum-spanning-tree Subspace Theorem certificate for automatic Collatz sources

This extends Hardy's exact two-place exclusion of the six three-state Fibonacci-address candidates, and Riemann's [three-state height reduction](riemann-qpoly-three-state-automatic-fibonacci-candidate-reduction.md), both inspired by read-only [Principia QPOLY](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/proof_skeletons.md). It permits a varying collection of named addresses whose repeat lengths are different, rather than a common two-address block. It is a necessary condition for divergent positive integer sources, not a Collatz proof.

Use shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. Let a normalized MSB-first binary automaton describe the genuine parity tape. In any fixed recurrent dyadic phase k, put L=2^k. For each finite address u, the limiting odd count in the first uL steps divided by L is a rational A(u). On a divergent positive orbit the actual height exponent is
```
lim log(x_(uL))/L = A(u) log 3 - u log 2.
```
The correction to the multiplicative height identity is o(L), since a nonrepeating positive integer orbit eventually leaves every finite bounded set. For u>0, the exponent is nonnegative and therefore strictly positive, by rationality and irrationality of log2/log3. For distinct positive u they are also distinct, since an equality would make log2/log3 rational.

For each u let a(u) be a lower bound on the number of immediately preceding all-odd blocks of length L, interpreted as an asymptotic ratio. The shift x→x+1 multiplies by 3/2 at an odd shortcut step, so 3^(a(u)L) divides x_(uL)+1 (or use floors if a(u)L is not integral). More generally any past periodic block can give a specified rational fixed-point form at 3, with valuation equal to its odd count, if its denominator is prime to 3.

For two distinct addresses u,v let h(u,v) be a certified length of repeated future state word in address units: then their actual parity words agree for h(u,v)L steps, hence x_(uL)≡x_(vL) (mod 2^(h(u,v)L)).

## Tree inequality

For EVERY nonempty finite address set I and every spanning tree E on I, divergence requires
```
Σ_(u∈I)(A(u)−a(u)) ≥ (Σ_(u∈I)u + Σ_((u,v)∈E)h(u,v)) log2/log3.
```
Here u=0 is allowed, A(0)=a(0)=0. The one-vertex case is simply the ordinary height bound from the past 3-adic divisibility.

Proof for |I|≥2: apply the standard p-adic Subspace Theorem (Schlickewei, cf. [Evertse exposition](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)) to the vector of actual x_(uL) and an extra constant coordinate 1. If 0 is among the addresses omit its fixed value x_0 and use it as a coefficient. At infinity use actual coordinate forms. At 2 use the oriented spanning-tree differences and the remaining root coordinate, together with 1; in the anchored case the root is the known x_0 and its incident differences are X_v−x_0Y. Incidence elimination makes these independent. The 3-adic forms are X_u+Y with Y. The product of the absolute values at infinity, 2 and 3 is bounded exponentially by the difference of the two sides of the displayed inequality times L log3. If it is strictly negative, the theorem confines the integer vectors to finitely many proper rational subspaces. A recurring linear relation is impossible: the positive-address coordinates have pairwise distinct strictly positive exponential rates, so the largest rate with nonzero coefficient dominates all lower rates and the constant. This contradiction proves the inequality. No effective Subspace Theorem bound is needed for the exclusion.

## Exact best subset and tree

Take the state words to a fixed finite cutoff. The repeated length h(u,v) is their longest common prefix. Sort the suffix words lexicographically and form the binary compressed trie using the minimum adjacent LCP as each split height. For ANY selected leaves, the maximum spanning tree weight is recursively the sum of child weights plus the split height if both children are selected. This follows from the cut property, or from Kruskal on the nested equivalence classes of common prefixes.

Let λ0=630929/10^6<log2/log3 (equivalent to 3^630929<2^1000000). Give leaf u score λ0 u+a(u)−A(u), and for each binary branch at height h compute
```
best_nonempty = max(best_left, best_right, best_left + best_right + λ0 h).
```
With an explicit tie-broken witness index set and the joining tree, a positive root score is an exact source exclusion. The use of a lower rational λ0 only weakens the certificate, since its total coefficient is nonnegative. Thus all subsets and all trees, not just pairs or groups with a single common repeat length, can be tested in one dynamic program on the trie. For example three leaves with common h and each positive cost between hλ0/2 and 2hλ0/3 evade every pair-sum test yet fail the three-leaf tree test. This is a structural distinction, not an assertion that such a configuration is realized by a Collatz tape.

Archive connections: [gauge-free maximum-spanning-tree marking](https://github.com/eliottcassidy2000/math/commit/5ad93a5c0cc3b777b2c3285c6b858830c8760077) matches the independence of incidence forms; [marked Cartier-shell trie recursion](https://github.com/eliottcassidy2000/math/commit/fdc50dbd0149eea08d9654b7c59154b4a1046f5b) supplies the exact comparison tree; [reverse ultrametric entropy/Ferrers read budget](https://github.com/eliottcassidy2000/math/commit/ced1dc5eeca3ee465626e3888271f4183efbdafb) motivates retaining per-address past precision in the cost rather than averaging it across a cylinder.
