# Two noncommuting permutations, exact odd-graph mixing and cutoff (rotation 45/223)
Inspiration [000019 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000019-walking-out-of-minicrypt) at level of noncommuting symmetry actions only. Standalone random walk on a named combinatorial graph; not a key agreement, code-equivalence method, or cryptographic result.

For n=2k+1 consider k-subsets of [n], with disjointness adjacency (odd graph O_(k+1); k=2 gives Petersen). P chooses a uniformly random disjoint k-set, degree k+1. This is projection between two labeled coset spaces of S_n: choose disjoint fixed k-sets S0,T0, stabilizers A,B. Uniform group element in gA maps T0 to uniform disjoint k-set from gS0; uniform lift in B returns to A-type set. So two alternating subgroup uniformizations induce exactly P² on marked sets.

## Literal two-step law
From S first choose a k-subset of complement size k+1 by omitting one c. Next choose a k-set from S∪{c}. Hence P² holds with probability1/(k+1), otherwise swaps one uniform inside site for one uniform outside site. It is exactly a lazy Bernoulli–Laplace model. No approximation; adjacency of the odd graph long walks is reduced to the Johnson slot move.

## All spectrum and finite exact chi-square
For an i-subset I, containment function 1[I⊂S] is mapped by P to (k+1−i)/(k+1)·1[I∩S=empty]. Expand latter by inclusion-exclusion over subsets J⊂I: the top coefficient is (−1)^i, rest lower layers. The nested containment spans have dimensions C(n,i) for i≤k: the successive inclusion operator U_j from j to j+1 subsets is injective for j<n/2 since U*U−previous UU*=(n−2j)I, checked by counting two-step incidence. Compose up to k. Self-adjointness then gives eigenvalues (−1)^i(k+1−i)/(k+1) with multiplicity C(n,i)−C(n,i−1), i=0..k.
Uniformity is stationary. For deterministic initial S, group transitivity gives diagonal projection mass multiplicity/C(n,k); hence
 χ²(P^(2t)(S,·)||uniform) = Σ_(i=1)^k [C(n,i)−C(n,i−1)] [(k+1−i)/(k+1)]^(4t).

At t=floor((k+1)(log n+c)/4), fixed real c, this converges EXACTLY to exp(exp(−c))−1. Indeed fixed i term→e^(−ci)/i!, and each term bounded by C^i/i! uniformly in large k since (1−i/(k+1))^(4t)≤exp(−4t i/(k+1)); dominated convergence. This is a whole chi-square cutoff profile, not merely the spectral gap.

## Total variation cutoff (window O(k))
Upper follows TV≤(1/2)√χ². For lower use overlap Y=|S_t∩S0|. Conditional mean at next P² step is μ+λ(Y−μ), μ=k²/n, λ=(k/(k+1))², from the explicit swap process. Its step changes by ≤1, so conditional variance≤1; total variance recursion Var(Y')≤1+λ² Var(Y) gives uniform O(k). Same bound stationary. At time (k+1)(log n−c)/4 (c>0 fixed then c→∞), shift of mean from μ is (k−μ)λ^t ∼ √n·e^(c/2)/4. Separating the means by their midpoint and Chebyshev gives TV≥1−O(e^(−c)). Thus cutoff at (k+1)log(2k+1)/4 two-projection rounds, window O(k). This concerns the marked-set quotient, not full permutation group mixing, and not a quantum algorithm.

Exact replay: 150 direct distribution evolutions for k=1..6,t=1..25 agree with chi-square formula. At k=2 Petersen, signed eigenvalues 1,−2/3,+1/3, multiplicities1,4,5; two-step eigenvalues squared. The odd-graph family connects triangle (k1), Petersen (k2), and higher odd graphs without claiming they are all diameter2 Moore graphs.

Three roots:
[Petersen Kneser incidence inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fractional-kneser-inverse-petersen-guard-threshold.md): actual complement-pair geometry, here stochastic.
[Berggren joint three-five clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/heraclitus-berggren-joint-three-five-petersen-clocks.md): generating noncommuting finite actions retain marks.
[Rooted Kneser seam strata](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/kneser-joint-seam-rooted-mark-strata.md): named complement interactions.
Peer [coherent distinct Kneser pair spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797997204024559) squaring singular values gives a quantum entropy; here the same signed eigenvalues determine an actual classical cutoff with exact χ² profile. Distinct from degree57 Moore existence and from cryptography.
