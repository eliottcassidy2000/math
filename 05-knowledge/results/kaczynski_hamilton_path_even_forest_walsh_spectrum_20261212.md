# The exact all-order Walsh spectrum of tournament Hamilton paths

The [marked-apex transfer](./kaczynski_marked_apex_metagraph_path_cover_recursion_20261212.md) reads two contacts at a time. On the whole binary orientation cube there is a stronger selection rule: a mark survives the uniform Walsh transform exactly when it is a union of disjoint **even-length paths**. Here are the exact coefficients, the weight of every degree, and the resulting random-tournament limit. This is an orientation-cube theorem, not a claim that an observed Hamilton count recovers a tournament or that Chan–Pak follows.

## Which arrangement survives?

Fix a reference orientation for each unordered pair and use a sign x_e for agreement with it. For a Hamilton order pi, the indicator of all its consecutive directed edges is
```
2^(-(n−1)) · prod_(consecutive arcs) (1 + x_e · reference-sign of that arc).
```
Sum over all vertex orders and expand. An edge set F can occur only if it is a linear forest: a degree-three junction or a closed cycle cannot be contained in a spanning path. Each nontrivial path component in F must be a consecutive block, in either direction; the remaining singleton vertices are also blocks. Reverse one of the nontrivial blocks. If that component has odd length, its selected sign changes and the coefficient cancels in pairs. If every component has even length, the product of reference signs is unchanged, and all orders of the blocks contribute the same sign.

Thus for a surviving F with e edges and b nontrivial components its coefficient is
```
2^b (n−e)! / 2^(n−1)
```
times the product of the reference signs along arbitrarily chosen traversals of its nontrivial component paths. The empty mark gives the mean mu=n!/2^(n−1). Every surviving F has nonzero coefficient. The largest degree is exactly the largest even integer at most n−1. This is sharper than simply saying global reversal kills odd total degree: it kills an even total arranged as two separate odd-length packets too.

## Count the squared coefficients at every degree

Let W_(n,r) be the sum of squares at degree 2r, including r=0, and c=n−2r. Then
```
W_(n,r) = n! c! / 4^(n−1) · [z^r] ((1+z)/(1−z))^c.
```
To see this, let k_j count components with 2j edges (including k_0 isolated vertices). Then sum k_j=c and sum j k_j=r. There are n!/(2^b prod_j k_j!) labeled forests of this type: take ordered blocks of prescribed sizes, divide by the two directions for each nontrivial path and by permutations among equally sized blocks. Multiplying by the squared coefficient leaves the factor 2^b/prod k_j!. Summing it over the type gives [z^r](1+2z+2z²+...)^c/c!. This yields the stated formula; no assumption on disjointness of actual Hamilton paths is required.

Consequently under independent edge noise with sign correlation rho, the covariance between the old and new Hamilton counts is exactly sum_(r≥1) W_(n,r) rho^(2r). This lets one read every independent-noise scale from the component census, while keeping the exact signs if a specified sequence of marked arcs is used instead.

## The pair read dominates a typical tournament

For independent fair orientations, put d_v=outdegree(v)−indegree(v). The normalized degree-two term is exactly
```
− [sum_v d_v² − n(n−1)] / [n(n−1)].
```
Indeed a wedge traversed through v multiplies its two outgoing signs with a minus sign, and summing over the two endpoints polarizes d_v². Its relative variance is 2(n−2)/(n(n−1)). All higher even levels have total relative variance O(n^(-2)). For r≤n/4 bound the coefficient by [z^r](1−z)^(-2c)≤(2n)^r/r!, and bound c!/n!≤(2/n)^(2r). For r>n/4 the factorial ratio is bounded by ceil(n/2)!/n!, and each coefficient by 2^(2n), giving a negligible total. Thus the exact high-dimensional path count is approximated in relative L² by a quadratic score statistic, with an error smaller than the leading fluctuations.

There is also a direct central limit theorem for the path count in this normalization. Write the centered score-square sum as a signed sum of products of two distinct edge variables, one product per wedge with coefficient ±2. For a joint cumulant of r wedges to be nonzero, their graph of shared edge variables must be connected (otherwise independence kills it), and each edge variable must occur an even number of times (otherwise every partition term in the cumulant vanishes). There are at most r distinct edge variables, whose underlying graph on tournament vertices is connected and hence uses at most r+1 vertices. Thus any fixed higher cumulant is O_r(n^(r+1)). Its variance is 2n(n−1)(n−2), so each standardized cumulant of order r≥3 vanishes. The normal moments determine the limit. The higher Walsh levels vanish at this scale in L², proving
```
sqrt(n/2) · (H/mu−1)  converges in law to N(0,1).
```
Compare [Janson's theorem for Hamilton cycles in random tournaments](https://doi.org/10.1002/rsa.3240060209); the exact forest weights here concern paths and also resolve the whole noise spectrum.

Three archive routes: [Walsh and oriented-matroid tournament charts](https://github.com/eliottcassidy2000/math/commit/3dacf5b0db2479a0ff966df31e8d1c1a04a281eb) supplied the signed cube view; [the two-apex integral seam](./euler_metagraph_two_apex_hamilton_response_and_integral_seam_20261212.md) supplied the exact boundary mark; [Hadamard's fixed-degree apex variance](https://github.com/eliottcassidy2000/math/commit/06d7fa4679026c0b962bc3d572fa825d8944d21c) suggested testing which quadratic read survives, rather than inferring independence from uncorrelated counts.
