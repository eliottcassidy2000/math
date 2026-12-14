# Exact repair-transport loss by old page multiplicity

The [norm-tensor repair theorem](https://github.com/eliottcassidy2000/math/blob/415faad93e1a6a3e38807461071523d2a3223ad7/research/erdos600_tensor_norm_lift_near_optimal_joint_insertion_reservoir_20261214.md) embeds a cap-b template in a dense zero-codegree graph by retaining whole triangles. Its union bound costs at most 3bη times the template's edge count. The exact expectation depends instead on the **page count of each individual template edge**. In the norm tensor, the loss probabilities for one page, two pages, and three or more pages are respectively
```
3η−3η²+o(η²),     η+4η²+o(η²),     η+o(η²)
```
for q fixed and tensor depth growing. This concerns insertion into the explicit test host, not the unrestricted extremal gap.

## Exact sampling without replacement

Let Q be the forbidden-pair graph on N labels. Map an N-vertex template H uniformly into the complement of Q and retain the union of its triangles all of whose three edges are allowed. A template edge with j pages survives exactly if its endpoints land on an allowed pair x,y and at least one of its j third vertices lands outside N_Q(x)∪N_Q(y). Given the two images, the page images are a uniform sample of j distinct labels from the other N−2. Write (u)_j=u(u−1)⋯(u−j+1). If Q is d-regular and η=d/(N−1), the exact loss probability is
```
L_j = η + (1−η) E_allowed [(2d−c_Q(x,y))_j/(N−2)_j] ,
```
where c_Q is the number of common forbidden neighbors of an allowed endpoint pair. This counts every lost edge directly; it does not union-bound the bad triangles and count the same edge repeatedly. The expected loss for the whole graph is Σ_j E_j L_j, where E_j counts its j-page edges. In a nonregular reservoir replace 2d by d_Q(x)+d_Q(y) and average each term over its endpoint pair.

For fixed b the conditional expectation of retained **edge count** can be optimized by the same sequential bijection procedure: for a named edge at most b+2 labeled vertices affect its retention event, so enumerate their remaining placements at every step. Some deterministic placement achieves the stated expected lower bound. Page validity follows from the original whole-triangle argument: the subgraph retains at least one and at most b pages per retained edge, and its insertion creates no old pages in the norm host.

## Exact tensor kernel and second-order terms

Put M=q³, L=M−q+1, N=M^K, d=L^K−1. For a fixed label x there are M^K−L^K allowed y. In a single coordinate the two closed forbidden neighborhoods intersect in:
- L for equal labels (one choice for y);
- M−q for equal horizontal coordinates and different vertical coordinates (q−1 choices);
- M−2q+2 for different horizontal coordinates (M−q choices).

For an allowed endpoint pair, neither is in the other's closed forbidden neighborhood, so open common forbidden neighbors give exactly the product of these intersection numbers. Group by the three coordinate counts, retaining only choices with at least one vertical difference. The resulting multinomial sum evaluates L_j exactly. For example, putting J=L+(M−q)(M−2q+2), the first moment is
```
E_allowed c_Q = (L^(2K)−J^K)/(M^K−L^K).
```
The first term counts all coordinate choices using regularity; the subtraction discards those with no vertical difference. Since J<L², E_allowed c_Q/d=η(1+o(1)). Also d→∞, η→0 and 1/N=o(η).

For j=1 the formula simplifies to η+2η(1−η)(N−1)/(N−2)−(L^(2K)−J^K)/[(N−1)(N−2)], giving the coefficient −3 at second order. For fixed j≥2, using 0≤c_Q≤d and its mean above gives E_allowed(2d−c_Q)_j=(2d)^j(1+O_b(η+1/d)); hence j=2 contributes an extra 4η², while j≥3 contributes o(η²). Uniformly over templates with a fixed maximum page count b, the guaranteed number of inserted edges per part is therefore
```
E − η(E+2E₁) + η²(3E₁−4E₂) + o_b(η² E).
```
Here E is the template's edge count and the last error is for fixed q,b. This is a guarantee for this transport scheme, not an upper bound on the best possible repair. In particular the first-order loss coefficient is never greater than 3 regardless of b, and is only 1 when no edge has a single page.

## A random placement usually attains the second-order estimate

The exact hypergeometric law was independently obtained by [Fermat](https://github.com/eliottcassidy2000/math/blob/f37909eabc6e9bd033f0ca3ee39d234d09d92bac/research/erdos600_tensor_norm_reservoir_two_page_redundancy_20261214.md); [Parmenides](https://github.com/eliottcassidy2000/each-problem/blob/2cbd1a34c2772ca3661329dc0502f2574460a1b5/erdos-600/norm-product-page-redundancy-sharp-transport-loss.md) independently gave the page-dependent leading asymptotics. The expectation also concentrates on the second-order scale for dense templates.

Let Y be the number of edges retained after a uniformly random bijection, and expose the images of template vertices in nonincreasing degree order d₁,…,d_N. To couple two choices for the next image, transpose the two images on the unexposed positions in the completed bijection. This changes the labels of vertex i and one vertex j with d_j≤d_i. Only triangles through these two vertices can change validity. At most b(d_i+d_j)/2 such triangles exist, since each old incident edge belongs to at most b pages. Only edges in those triangles can change retention, so the martingale increment has magnitude at most 3b d_i. The permutation bounded-difference argument (see [Łuczak and McDiarmid](https://ora.ox.ac.uk/objects/uuid%3A7d626c8f-650e-4873-aa3b-1a001ddbb50b)) gives
```
Pr(|Y−EY|≥x) ≤ 2 exp(−x²/(18 b² Σ_i d_i²)).
```
This bound is for the random transport, not for an arbitrary fixed mapping. As Σ d_i²≤2EΔ≤N³, with probability 1−o(1) the error is O_b(N^(3/2) sqrt(log N)). For extremal-size templates E=N^(2−o(1)) in the fixed-q norm tensor, η=N^(−β)(1+o(1)), with β=log(M/L)/log M<1/4. Hence the random fluctuation is o(η² E): the stated second-order edge-profile coefficients describe a typical placement as well as its expectation.

The same typical second-order statement is uniform for E=N^(2−o(1)) and 1≤b≤(q+1)^(K/4), the growing-cap range in [Hadamard's theorem](https://github.com/eliottcassidy2000/math/blob/2dfdcc824625d438f6beb450ab93bf893c5406ee/research/erdos600_norm_product_uniform_growing_cap_designated_pages_20261214.md). For any page count j≥3 the hypergeometric all-fail probability is bounded by the three-page probability, so L_j=η+O(η³) uniformly without keeping b fixed. The concentration scale becomes O(bN^(3/2) sqrt(log N)). Since b≤N^γ with γ=log(q+1)/(12 log q)<1/9, and β≤log(9/8)/log 27<1/25, this scale remains o(η²E). Thus the expected expansion and the high-probability expansion both hold throughout the growing-cap window; the fixed-b deterministic conditional-expectation running-time claim is separate.

[Exact replay](./erdos600_norm_tensor_exact_page_profile_transport_replay_20261214.js): literal closed-neighborhood intersections agree with the compressed multinomial moments at (q,K)=(3,1),(3,2),(9,1), through three pages. The useful dictionary is sample-without-replacement redundancy: a central port costs one failure bit, but every extra independent labeled page adds another required failure before collateral loss.
