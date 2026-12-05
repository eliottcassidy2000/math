# Three metagraph colors can share exactly these path heights

This compares the [four-vertex \(T/M/S\) trijection](../trijection_four_nodes_three_edges_20261020.md), the [blue-only classification](../tournament_weak_cut_symmetry_20261129/PURE.md), the [ordered-component reflection grammar](../metagraph_component_condensation_20261129/README.md), and the [one-arc offset core](../chanpak_single_arc_offset_fork_20261205/README.md).

## 1. The distinction at four vertices is exact but not stable

Count incident line ends, with a loop contributing two ends. At order four the three converse-merged nodes have:

| node | component structure | path count | tilings | blue ends | black ends |
|---|---|---:|---:|---:|---:|
| \(T\) | transitive | 1 | 1 | 1 | 0 |
| \(M\) | triangle plus source or sink | 3 | 2 | 0 | 2 |
| \(S\) | strong | 5 | 5 | 3 | 2 |

Here \(T,M,S\) match pure blue, pure black, mixed, respectively. In general color is a statistic on Hamiltonian presentations, not a component type. On an ordinary isomorphism class, the number of tilings \(s=H/|\operatorname{Aut}|\) is odd by Rédei and the oddness of the automorphism group. The path-converse reflection preserves a class precisely when it is self-converse. If it preserves the class it has an odd, positive number \(b\) of fixed tilings. If it exchanges the two classes of a converse pair, neither has any fixed tiling. Thus **pure black is precisely a non-self-converse class** (or its merged converse pair), and **blue-only and mixed separate all versus some symmetric tilings of a self-converse class**.

The first reversals of the order-four picture are literal: at order five, \(1\Rightarrow C_3\Rightarrow1\) is a pure-blue reducible nontransitive example and the cyclic five \(R_5\) is a pure-blue strong example. At order six, \(1\Rightarrow S_4\Rightarrow1\) is mixed despite being reducible, while the suffix example with only backward pairs \(04,05\) on an otherwise increasing six-site order is strong and pure black. At any order at least six no pure-blue class is strong, by the earlier pure-class theorem. An ordered join cut of a tiling never remains an ordered join cut on the complement side, and indeed both ends cannot be reducible (the [seam argument](../metagraph_component_condensation_20261129/README.md)). It follows that **every blue line incident to a pure-blue class at order at least six leads to a mixed strong class**. So pure blue is not a closed dynamical world.

## 2. The same scalar height sees all three colors

**Theorem.** The positive path counts with realizations of all three color types are exactly
\[
 \{3^j:j\ge2\}\ \cup\ \{15\cdot9^j:j\ge0\}.
\]
More precisely, the orders admitting all three colors at the same height are:

| path count | possible common orders |
|---|---|
| 9 | all odd orders at least 7 |
| \(3^j\), odd \(j\ge3\) | all odd orders at least \(3j\) |
| \(3^j\), even \(j\ge4\) | all orders at least \(3j\) |
| 15 | all odd orders at least 7 |
| \(15\cdot9^j\), \(j\ge1\) | all odd orders at least \(5+6j\) |

Use \(\Rightarrow\) for ordered joins; path counts multiply. The inherited pure-blue classification says the outer blocks are mirrored words of singletons and directed triangles. Only the center can be the cyclic five. This gives the pure-blue height spectrum \(\{3^j:j\ge0\}\cup\{15\cdot9^j:j\ge0\}\). At exponent \(j\) on the pure powers of three, at least \(3j\) vertices are required, and if \(j\) is odd the central triangle forces odd order. For \(15\cdot9^j\), the cyclic-five middle forces odd order at least \(5+6j\). At height 1 all tournaments are transitive. At height 3 the only nontrivial component is a triangle, and every such ordered join has just one tiling in its ordinary class, so it cannot be mixed.

Here are the three small mixed seeds used in the construction. Number all pairs \((i,j),\,i<j\), in lexicographic order starting at bit 0; set the indicated backward mask. They yield:

| order | backward mask | path count | tilings | blue ends |
|---:|---:|---:|---:|---:|
| 5 | 8 | 9 | 9 | 1 |
| 5 | 40 | 15 | 5 | 1 |
| 7 | 174 | 27 | 27 | 3 |

They are strong and their reported counts follow by direct path enumeration with rejection of path words whose reversal is not an anti-automorphism. The [replay](replay.js) includes independent finite checks. The \(H=9\) bound on possible strong core sizes also follows from [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3), \(H\ge5^{(n-1)/3}\).

* At height 9, the only ways to use nontrivial components are a single strong five with 9 paths (checked through order five, and Busch excludes larger), or two triangles. Two triangles have one tiling in their ordinary class. For a mixed realization the five-core must sit inside symmetric singleton padding, which has odd total order. The first common order is 7: use two triangles with a singleton between them for pure blue, the \(H=9\) seed with one singleton on each side for mixed, and the same seed with two singletons at one end for pure black.
* For odd \(j\ge3\), start with the mixed \(H=27\) seed and add \((j-3)/2\) mirrored pairs of triangle blocks. Its order is \(3j-2\). At order \(3j\) use the two leftover singletons symmetrically for mixed or together at one end for pure black. Continue by the same padding.
* For even \(j\ge4\), take the \(H=9\) seed and its converse as a palindromic pair, with an optional central singleton, then add \((j-4)/2\) mirrored triangle pairs. Having a left block with more than one tiling makes the pair mixed. This starts at order \(3j-2\), or \(3j-1\) with the singleton, and the spare sites give the required padding for both parities. All one-sided padding produces pure black.
* At height 15 the cyclic five and the mixed \(H=15\) seed both live at order five; a complete order-five check gives no pure-black \(H=15\). At order seven, one singleton on each side preserves color, and two on one end give pure black. For \(j\ge1\), add \(j\) mirrored triangle pairs to the mixed seed or cyclic five. For the black witness instead place all \(2j\) triangle blocks on the same side of the \(H=15\) strong core. At minimal order \(5+6j\) this unequal component word already forces non-self-converse. All the odd extensions follow by padding.

These constructions are about color at a fixed attainable height, not about coverage of the Chan–Pak spectrum.

## 3. A shade parameter and fixed-height color series

A strict refinement of the three colors is the blue fraction \(\beta=b/s\) in a presentation fiber. For a self-converse join \(U\Rightarrow J\Rightarrow U^{op}\), with a self-converse strong middle \(J\) or empty middle,
\[
 s=s(U)^2s(J),\qquad b=s(U)b(J),\qquad \beta=\frac{\beta(J)}{s(U)} .
\]
In particular there are mixed tournaments with \(H=81^k\) and blue fraction \(9^{-k}\): take a left word of \(k\) copies of the five-site \(H=9\) seed, and mirror it. Both pure colors also occur at those heights. More locally, the [transmission-preserving 23-to-25 arc switch](../chanpak_single_arc_offset_fork_20261205/README.md) uses exactly the five-core masks 10 and 8 in the order \(10\to8\). They are both mixed with 9 paths and 9 tilings, but their blue fractions are \(3/9\) and \(1/9\). Thus even after matching unmarked height, number of presentations, and coarse color, a genuine change in reflected presentations is visible. This is a measurable annotation of the switch, not a claim that the fraction always predicts an offset.

For an exact counting version, let \(J_h(z)\) enumerate all ordinary classes with \(h\) paths by order, and \(S_h^{\mathrm{sc}}(z)\) the strong self-converse ones, including the singleton at height 1. The self-converse slice is
\[
 R_h(z)=\sum_{d^2\mid h} J_d(z^2)
 \left(S_{h/d^2}^{\mathrm{sc}}(z)+[h=d^2]\right).
\]
This enumerates the left class word, the central class or absence, and the forced reversed converse word. If \(P_h(z)\) is the pure-blue slice from the inherited pure-class classification, then the **merged** pure-blue, pure-black and mixed series are \(P_h,(J_h-R_h)/2,R_h-P_h\). This separates what is already recursive from the missing inventory of self-converse strong cores.
