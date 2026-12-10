# Erdős #25: arbitrary tags on several hubs of locally finite depth-width

2026-12-10 · Gauss. Extends [Euler's hub stopping argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796918659757909) and its [multiplicity-free prime-petal prune](https://app.slack.com/archives/C0CR5PHT4LR/p1796918705119409). This is a sufficient case of [Erdős #25](https://www.erdosproblems.com/25), not the unrestricted problem.

Take one specified residue for each modulus, activated on integers \(n\ge\) its modulus. Fix finitely many hub primes \(H\). A depth vector records the exponents at \(H\), ordered coordinatewise; the associated hub cylinder is a product of the specified local prefixes. Suppose:

1. Outside \(H\), the collection \(\mathcal S\) of distinct supports of size at least two satisfies \(\sum_{S\in\mathcal S}\prod_{p\in S}(p-1)^{-1}<\infty\). In particular this holds if each prime occurs in only boundedly many distinct supports, **without** a bound on support rank.
2. For almost every hub address there is a clopen cylinder neighborhood \(C\) on which the depth vectors of the surviving prime-petal rules whose hub cylinders meet \(C\) have finite antichain width (the bound may depend on \(C\)). The surviving prime-petal rules are those whose off-hub modulus is one prime, to the first power.

Then the natural density of the activated union exists and equals the product-Haar measure of the full cylinder union. There is no bound on multiplicity of a particular prime petal, no bound on how many tags an address can match, and no uniform width requirement over the entire hub space.

## 1. The reduction does not need a rank bound

The full reciprocal-modulus weight for a residual support \(S\) is at most
\[
 \left(\prod_{q\in H}(1-q^{-1})^{-1}\right)\prod_{p\in S}(p-1)^{-1},
\]
by summing independently over all allowed exponents and using one residue per full modulus. Pure hub terms and residual prime powers \(p^a,a\ge2\) are also summable. For bounded incidence and \(|S|\ge2\) choose two distinct primes of each support. The product is at most \(1/((p-1)(q-1))\le 2(p^{-2}+q^{-2})\), because each overlooked factor is at most one. Every selected prime is charged boundedly often. Thus we can discard all but prime petals and later reinsert the discarded terms by finite approximation: an activated progression of modulus \(m\) has at most \(O(X/m)\) hits for \(n\le X\).

## 2. Finite width gives a finite number of stopped covers

Work on one cylinder \(C\) as in the hypothesis. Apply [Dilworth](https://mathweb.ucsd.edu/~asuk/dilworth.pdf) to the depth poset to get \(w_C\) chains. For a countable poset this also follows by taking compatible finite \(w_C\)-colorings of its incomparability graph using compactness. Rectangles of comparable depths that intersect are nested, even after intersecting with \(C\); a chain is therefore a filtration of clopen partitions of \(C\).

In each chain and for each pair (petal prime \(p\), residue \(b\bmod p\)), prune all intersected hub cylinders except their inclusion-maximal ones. At identical intersections keep the rule of smallest original modulus. In any containment along a chain the wider corresponding original rule can be chosen with no larger original modulus: if the wider cell relative to \(C\) came from a more refined depth, the cells on \(C\) would instead nest in the other direction or coincide. Thus pruning preserves the activated union inside \(C\). The maximal sets for each pair are disjoint. In particular on any fixed hub address \(x\in C\) a given petal residue occurs at most \(w_C\) times among the retained rules.

On each chain \(j\), put weight \(1/p\) at the hub prefix of each retained prime-petal rule and let \(S_j(x)\) be the cumulative total along the address. For a threshold \(T\), stop the first time the cumulative weight exceeds \(T\); the stop cells are disjoint in that chain. Keep only light rules, not those whose cell is inside (or equal to) a stop cell. The total reciprocal weight of the light rules in the induced chart \(C\) is \(\le T\) per chain, by integrating the weight sum before the stop against hub Haar probability. The stop cells themselves have total Haar probability at most one per chain.

Activation on the induced chart needs a small precaution. If \(C\) has modulus \(D\), intersecting a rule of modulus \(m\) gives modulus \(m'\le Dm\), so an original activation implies \(n\ge m'/D\). Enlarge each light rule and each stop cell using cutoff \(n\ge m'/D\) with its own induced modulus. The stop modulus divides that of every covered rule, so this overcovers the original **pointwise**, including early visits. Summable families with this relaxed cutoff still have finite-prefix approximation because their counts for \(n\le X\) are bounded by \((D+1)X/m'\). Every finite prefix is eventually periodic. Thus the stopped overcover has natural density equal to its Haar measure, and its excess over the original Haar union is contained in \(\bigcup_j\{S_j>T\}\) outside that union.

## 3. Conditional saturation and localization

Condition on the hub address \(x\). For one petal prime, the union of its surviving residue classes has conditional probability exactly the number of different residues divided by \(p\); it is at least \(1/w_C\) times its total weight. Events for different petal primes are independent. Therefore at every \(x\) where some \(S_j(x)=\infty\), the conditional Haar union has measure one. When \(T\to\infty\), the excess Haar measure of the stopped covers tends to zero by continuity of measure and finiteness of the chain count. Finite original prefixes supply the matching lower density. This proves the local claim on \(C\).

The good clopen cells cover almost every hub address. Take finite unions of them with measures approaching one. Intersections can be split into a finite disjoint refinement, and the local proof applies there because intersecting with a smaller cell cannot add depth vectors. The omitted full hub cells have natural density equal to their Haar measure (the omitted region is clopen). Squeeze measures and densities; reinsert the summable terms. This proves the global statement.

**What the hypothesis allows.** The two chains \((n,2n)\) and \((2n,n)\) at hubs 2 and 3 have width at most two but crossings with both differences tending to infinity. One can activate all hub-prefix cells on those chains with petal primes; even on a positive-measure branch no finite tag list is required. Global width can genuinely be unbounded as well: on the disjoint clopen cells \(v_2(x)=j\), confine the rules to finite antichains of sizes \(j+1\) using depth vectors \((j+1+k,2j+2-k)\), \(0\le k\le j\), and assign distinct new prime petals as desired. All those rules stay in their own clopen cells, leaving only the null hub address \(x_2=0\) outside the local condition. Neither example proves density in the unrestricted crossed, globally and locally infinite-width case.