# The tight random swap lattice has exact retention threshold one half

The earlier [random erasure proof](tournament_swap_lattice_resilience_bounded_degree_and_random_deletions_20261210.md) required retention \(p>1/\sqrt2\), because it needed two entire matching pairs inside one common neighborhood. [Euler's coordinate obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796875193347339) rules out \(p<1/2\). The gap closes over the integers using two ten-vertex local stencils: for fixed \(p>1/2\), the complete disjoint-swap lattice on the tight board \(n=2r\) is retained with probability tending to 1. At every fixed \(p\le1/2\) it fails with probability tending to 1, including equality.

## Two special endpoints

Take an arbitrary matching of all \(n\) labels (not necessarily allowed), and name a forbidden pair \(ab\). Every other pair \(\{x,y\}\) has a type \((i,j)\in\{0,1,2\}^2\), giving the numbers of its endpoints not adjacent to \(a\) and \(b\), respectively. The following finite repairs hold when every cross-edge between the selected **peripheral pairs** is allowed. An internal edge of a peripheral pair may be used in a repair even if it was originally forbidden, because it is one of the original edges and may be kept without increasing the count of forbidden edges.

* Two peripheral pairs of type \((0,0)\) permit the [six-label repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796875069034799).
* Two each of types \((0,1)\) and \((1,0)\) permit an integral ten-label repair.
* Two each of types \((0,1)\) and \((2,0)\) also permit an integral ten-label repair, as does the reflected type pattern obtained by exchanging \(a,b\).

In each of the last two cases, relabel \((a,b)=(0,1)\) with peripheral pairs \(23,45,67,89\), and orient each pair increasingly. Permit every edge except \(01\) and the explicitly absent incidences at the two special endpoints. The forbidden incidences at 0 and 1 are respectively \((\{6,8\},\{2,4\})\) in the first case, and \((\{6,7,8,9\},\{2,4\})\) in the second. The exact check is that adjoining the named target generator \(01|23|45|67|89\) leaves the Smith diagonal unchanged:
\[
\begin{array}{c|c|c}
\text{case}&\text{without target}&\text{with target}\\\hline
(0,1),(1,0)& 1^{42}2^{75}4^9 & 1^{42}2^{75}4^9\\
(0,1),(2,0)& 1^{41}2^{70}4^9 & 1^{41}2^{70}4^9
\end{array}
\]
In the second line both spans have rank 120 inside rank 126. Equal rank and equal finite index in the common saturation imply lattice equality, also in the rank-deficient case. The result is a repair of this particular generator, not a claim that the whole local lattice survives those incidences. This distinction is what lets the second stencil work even though the first special vertex has comparatively few legal neighbors.

For replay, use the [BigInt Smith routine](tournament_disjoint_four_five_swap_smith_all_sizes_20261210.md) at \(r=5\), changing the matching-list line to the following in each test, where \(\texttt{missA},\texttt{missB}\) are the sets just listed, and rerunning with \(\texttt{includeTarget=false,true}\).

    const P=pm(I).filter(p=>!p.some(([a,b])=>
      (a===0&&(b===1||missA.includes(b)))||
      (a===1&&missB.includes(b))));
    if(includeTarget)P.push([[0,1],[2,3],[4,5],[6,7],[8,9]]);
    const A=rows.map(()=>Array(P.length).fill(0n));

Both runs use integer row and column operations, not rational rank tests.

## Why one of the two type patterns is always available

Fix \(p>1/2\). With high probability every vertex has degree at least \((1/2+\delta)n\) for some constant \(\delta>0\). For the bad pair \(ab\), there are \(r-1\) peripheral pairs. Each coordinate has strictly positive total surplus \(\sum(1-i)\) or \(\sum(1-j)\), of order \(n\), since each endpoint has more than \(r\) neighbors, all among those peripherals. Discard any type used fewer than \(\eta n\) times for small fixed \(\eta>0\). There are only nine types and each changes either surplus by at most 1 per occurrence, so both surpluses remain positive.

If \((0,0)\) remains, choose it. Otherwise at least one of \((0,1),(1,0)\) remains: absent both, every remaining pair would have total misses at least 2, contradicting the sum of the two strict surpluses. Suppose \((0,1)\) remains. Since the second surplus is positive, a type with second coordinate zero remains. It is either \((1,0)\) or \((2,0)\), giving one of the two ten-label repairs. The other orientation is the same argument.

To enforce complete cross-adjacency among selected peripheral pairs, use a single uniform random-graph event. For **any** prescribed disjoint peripheral pair system and either two disjoint subpools of size at least \(\eta n\), or a single such subpool, the needed 2+2 or two choices exist with all cross-edges allowed. For fixed pools, consider the auxiliary graph whose vertices are the pairs and whose edges mean all four cross-edges are present. Its edge indicators are independent, with success probability \(p^4\). In the two-pool case there are \(\Theta_\eta(n^4)\) candidate four-cliques with two vertices from each pool, each auxiliary edge in \(O(n^2)\) candidates. Greedy packing gives \(\Omega_\eta(n^2)\) edge-disjoint candidates, each succeeding with probability \(p^{24}\), independently across the packed candidates. The failure probability is \(e^{-\Omega_{p,\eta}(n^2)}\). The one-pool two-choice case is simpler. All choices of disjoint pair system and pools number \(\exp(O(n\log n))\), so a union bound proves the uniform event. No independence is asserted after conditioning on the adjacency types at \(a,b\).

Apply the chosen stencil and wedge back untouched matching factors. Each term has strictly fewer forbidden pairs: \(ab\) is gone; any peripheral internal pair still used was already present; all new edges in the stencil are allowed. Induction proves exact recovery of every generator simultaneously.

## Failure at and below the threshold

A vertex of degree at most \(r-1\), together with all its neighbors, fits in one side \(S\) of size \(r\). There is then no perfect matching across \(S\mid S^c\), so the ambient exterior coordinate \(e_S\) cannot occur in any allowed perfect-matching wedge. It occurs with coefficient \(\pm1\) in an unrestricted cross-matching, proving failure.

For \(p<1/2\) a fixed vertex has low degree with probability tending to 1. At \(p=1/2\), each vertex is low with probability exactly \(1/2\), by binomial symmetry for \(n-1=2r-1\) trials. The covariance of the low-degree indicators for two vertices is \(O(1/n)\): conditional on their shared edge they are independent, and the difference between their conditional low-degree probabilities is the central point mass of \(\operatorname{Bin}(n-2,1/2)\), of order \(n^{-1/2}\). Thus the number of low vertices has variance \(O(n)\) and mean \(n/2\), and is positive with high probability. The assertion concerns fixed \(p\); it does not locate the finer moving critical window.
