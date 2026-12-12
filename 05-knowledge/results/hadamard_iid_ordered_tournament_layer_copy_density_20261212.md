# Proper copy density in iid nested tournament layers

Fix a finite family of finite strongly connected tournaments S_a, with all sizes in [m,2m), and give the isomorphism types positive probabilities p_a. Draw independent X_i of law p, and put S_{X_1}, S_{X_2}, ... in ordinal sum, with every arc from an earlier layer to a later one. Write a <= b for induced embeddability and u_a = sum_{b >= a} p_b. Almost surely the largest asymptotic physical-vertex density of the image of a proper induced self-embedding is
\[
d_* = \left(\sum_a p_a/u_a\right)^{-1}.
\]
More precisely, every proper embedding has upper density at most d_*, and one has density exactly d_*. The same statement holds for ordered symbol layers with any finite reflexive compatibility relation (write u_a for the mass of legal targets), when density counts layers.

## Proof

A strongly connected source layer lands within one target strong component. Two source layers cannot share a target component since each has at least m vertices. The orientation across layers forces the target indices to be strictly increasing. Conversely any increasing compatible list of target indices extends to an induced embedding by choosing a local injection in each layer. The only possible proper embeddings omit at least one target layer: if every target layer is used, strict increase forces identity on indices, and then every local injection is a bijection.

Fix an index k for the first omitted layer. Match source and target indices identically up to k-1. From k onward, take the earliest compatible index strictly beyond the previous match, but for the first match start at k+1. The search finishes almost surely and componentwise minimizes the landing indices among embeddings with that initial omission, by induction. It suffices to do this simultaneously for countably many k.

For a fixed k let J_i be the greedy landing index. After the first search, J_i >= i+1. Thus X_i is always already revealed *before* searching for J_i when i>k. With the filtration up to J_{i-1}, the unexplored tail is still iid, by the stopping-time property. The conditional law of G_i = J_i-J_{i-1} is exactly Geom(u_{X_i}) on the positive integers. Their centered versions G_i-1/u_{X_i} are martingale differences of uniformly bounded second moment. The weighted series with terms divided by i converges almost surely by the L^2 martingale criterion, and Kronecker's lemma gives the vanishing unweighted average. The ordinary strong law for 1/u_{X_i} then yields J_n/n -> sum_a p_a/u_a. No independence of the G_i is asserted: the search exposes letters that later become demands.

For physical-vertex densities let V_n be the total size of the first n layers. Almost surely V_n/n converges to the same positive mean along both source and target indices. At the end of target layer J_i the image contains exactly V_i vertices. Greedy therefore attains d_* at those edges and in between, since J_{i+1}/J_i tends to 1. For an arbitrary embedding's landing indices K_i >= J_i, every target prefix has completed at most as many source layers as the greedy one; the presence of at most one partially read image layer changes the count by fewer than 2m vertices. This proves the claimed upper bound even when the competing embedding has no density limit.

## Exact consequences

* Antichain: u_a=p_a, so d_*=1/s for s positive-probability types, regardless of their frequencies.
* Uniform chain: d_*=1/H_s for s types, versus 1/s in the antichain. This is physical: use the s tournaments of sizes s+2 through 2s+1 obtained from a transitive spine by reversing the first-last arc. They are strong via the spanning directed cycle. Keeping both extreme vertices gives all smaller chain embeddings, and size excludes the reverse embeddings.
* For an abstract product order with a product letter law, the inverse density multiplies exactly, since upward masses multiply. For a uniform Boolean d-cube the density is (2/3)^d; for d independent uniform chains of length s, it is H_s^(-d).
* There is a second exact meaning for the denominator in the poset case. Give each type an independent exponential clock of rate p_a and read types in clock order. Count a record when no earlier type dominates the arriving one. Type a contributes with probability p_a/u_a, so the inverse copy density is the expected number of these upward records. This is a finite, single-permutation interpretation of the cost of an infinite same-word shift.

This is a theorem for the ordinal sum and the stated layer-size window, not an unrestricted embedding assertion about the unaugmented Rule 30 physical cone. In the separator framework the same proof applies once an embedding theorem gives the exact increasing compatibility rule. The Markov case cannot in general replace the conditional geometric gap by its iid mean.
