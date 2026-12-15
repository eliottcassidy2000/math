# Several cuts of a returned tree: exact ports, a giant component, and a star

The [one-edge Borel/Catalan cut law](https://github.com/eliottcassidy2000/abstract-structures/blob/6d6381a6653d764dc0c9aa23c24f6da7502e107c/marked-matching-walk/fixed-cycle-two-sampler-edge-cut.md) extends to several randomly chosen switches. Fix the return cycle. Choose the named tree either by a uniform physical switch history H or by a uniform compatible tree R. Remove q−1 uniformly selected distinct tree edges, q≥2; independently order the resulting q components uniformly at random. Write their sizes s_1,…,s_q and Q for the tree tracing how those components were connected.

Set Z_H(s)=s^(s−2), with Z_H(1)=1, and Z_R(s)=(s−1)! FC_(s−1). For either sampler let Z be its corresponding sequence. Then the joint count, normalized to a probability for ordered sizes and a prescribed block tree Q, is
```
 binom(n;s_1,…,s_q) · prod_i Z(s_i) · prod_i V(s_i,deg_Q(i))
 ----------------------------------------------------------
                  q! binom(n−1,q−1) Z(n)

 V_H(s,d)=s^d,                 V_R(s,d)=(3s−2)^(overline d).
```
Here the overline denotes a rising factorial. In particular the q−2 Prüfer coordinates of Q, given the component sizes, are iid with probabilities s_i/n under H. Under R they are a Pólya sequence with initial weights 3s_i−1. The latter statement is for the ordered Prüfer string itself, not only its occupancy counts. Repeated use of a port therefore changes the marked law even when all component sizes are held fixed.

## Why the ports rise

All the statistics here forget the global vertex names but keep the independent component ordering, so conditioning on a particular terminal cycle does not change their joint law: relabeling acts transitively on cycles and preserves both joint sampling laws. Before conditioning, H is uniform on Cayley trees and R weights a tree by prod_v deg(v)!. On each labeled component choose its internal tree. To rejoin a component with d incident block edges, these edges are distinguishable by their other block endpoints. If m_v of them land at v, relative to the old factorial weight the cost is (deg(v)+1)^(overline m_v). Summing over allocations of the d named edges gives
```
 sum_{sum m_v=d} d!/(prod m_v!) · prod (deg(v)+1)^(overline m_v)
       = (sum_v (deg(v)+1))^(overline d)
       = (3s−2)^(overline d).
```
The first identity is the ordinary convolution of the negative-binomial generating series (1−z)^(-a). Under H the endpoint choices are simply s^d. Finally every assembly of internal trees, block tree and endpoints yields exactly one marked cut tree, with no cycle or ambiguity. This proves the probability formula, including the q! factor even when some sizes tie.

Sum over Q via its Prüfer word:
```
 H: sum_Q prod_i V_H(s_i,d_i) = (prod_i s_i) n^(q−2).
 R: sum_Q prod_i V_R(s_i,d_i)
       = (prod_i (3s_i−2)) (3n−q)^(overline(q−2)).
```
In the latter each block uses one initial port factor and the remaining occurrences come from its weight 3s_i−1, proving the stated Pólya law.

## Limits for a fixed number of cuts

**One giant and a star.** Let p_H and p_R be the one-cut smaller-side limit distributions in the source. With probability tending to one there is a unique giant of size n−O_P(1). In a uniform order, the other q−1 sizes converge jointly to q−1 independent draws from p_H or p_R as appropriate. Indeed, fix their candidate sizes and ask for the macroscopic size to be in slot q. The displayed summed counts, Stirling and the Catalan asymptotic give
```
  Pr(s_1=k_1,…,s_(q−1)=k_(q−1), s_q=n−sum k_i)
       → (1/q) prod_i p(k_i).
```
For H the falling factorial from the multinomial and the Cayley ratio contribute exp(−sum k_i); for R the large-component Z ratio cancels the multinomial powers and contributes (4/27)^(sum k_i), and the rising-port factors contribute 3 per small block. Each p sums to one, so by summing on finite boxes and then increasing the boxes there is no missing mass. By the conditional Prüfer laws, with high probability all q−2 letters of the block tree are the giant's label: the other letters have only O_P(1) total weight against order n. Thus Q is asymptotically a star centered at the giant. The small components are not assumed independent at finite n.

**All sides macroscopic.** For 0<α<1/q, the ratio R/H of the probabilities that every cut component has size ≥αn tends to
```
 (sqrt(2/3))^(q−1).
```
In fact, with x_i=s_i/n bounded below by α, the size probability has uniform asymptotic n^(−3(q−1)/2)·q^(−1)·prod_i x_i^(−3/2) times a factor: (2π)^(-(q−1)/2) for H and (3π)^(-(q−1)/2) for R. For H apply Stirling to s^(s−1)/s!∼ e^s/(sqrt(2π)s^(3/2)). For R use (3s−2)Z_R(s)/s!∼3 FC_(s−1), with FC_j∼sqrt(3)/(4sqrt(π)) (27/4)^j j^(−3/2). The same uniform support of the size tuples on both sides allows summation. This recovers the ratio sqrt(2/3) at one cut and gives its exact power at any fixed number.

Archive parallels: [the tetrahedral cross-ratio frame](https://github.com/eliottcassidy2000/math/commit/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e) distinguishes which concrete local ports are glued, [conditional neighbor capacity in the Gilbreath Newton block](https://github.com/eliottcassidy2000/math/commit/c5042e961c0190ef02d395ccbaeb78ce090c32d8) requires paying on a named physical rail, and [the ramified Witt comparison budget](https://github.com/eliottcassidy2000/math/commit/48032685325f0119812e67ac712f9f31404d3c3f) retains a different shared constraint when adding a port. This is a model of marked composition, not a prime distribution law or a height theorem.
