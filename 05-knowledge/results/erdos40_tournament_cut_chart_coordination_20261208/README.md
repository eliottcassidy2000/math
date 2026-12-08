# Synchronizing nested chart matchings: switching cuts and a nonsplit replacement

This continues the [literal nested-chart construction](../erdos40_nested_chart_landing_20261208/README.md). An independent chart read reveals two possible endpoints in each coordinate but forgets which belongs to which global point. This note uses the tournament idea of a marked comparison: synchronize those endpoint bits by observing what changes across a cut. It also constructs a different coupling that replaces the local readings instead of appending tags. Neither construction closes the infinite density problem.

## 1. The ambiguity is a switching cut on active coordinates

Work over a field K of odd characteristic. A coordinate is active if its two proposed endpoints differ. Let the signed difference there be delta_i, and let epsilon_i in {−1,+1} denote the choice of which endpoint belongs to the first point. Unordered pairs identify simultaneous reversal of all signs. Each active pair i,j has a signed reading epsilon_i epsilon_j, and changing the proposed matching flips precisely the edges across the associated cut. This is the same cut-switching mechanism used in the tournament work; a choice of reference direction merely sets the sign convention.

If the edge ij reads x_i x_j, its sum over the proposed pair equals

    (s_i s_j + epsilon_i epsilon_j delta_i delta_j)/2,

where s_i is the known sum in coordinate i. On active vertices the nonzero product delta_i delta_j lets this mark determine the relative bit exactly.

Let G be the graph of available edge marks, and let S be the active set. The exact number of matchings consistent with the readings is 2^(c(G[S])-1) for nonempty S. There is one choice of simultaneous reversal within each connected component and no other freedom. For empty S the count is one. The worst case across all inputs is 2^(alpha(G)-1): representatives of components form an independent set, and an independent active set attains equality. Thus a spanning tree can synchronize the full active set but fails when the connector is inactive. A cap of two needs alpha(G)<=2. Turán's theorem in the complementary graph then gives at least binom(k,2)-floor(k²/4) separately stored edge marks, attained by two disjoint cliques as evenly sized as possible.

A fixed finite tournament label or a bounded number of extra colors cannot be a general fix. On a full m by ... by m chart product, append any tag from a fixed finite palette. One color class has positive density, and hence contains a Cartesian box with two distinct levels in every coordinate for large m, by [Erdős's multipartite extremal theorem](https://renyi.hu/~p_erdos/1964-13.pdf). All 2^(k-1) antipodal pairs of that box still agree on their old coordinate sums AND their extra tag sums (both endpoints have the same tag). The same obstruction works after restricting the product to any fixed positive proportion. This does not exclude a palette growing with scale or a poorer subset.

## 2. An optimal compressed bank: k−1 scalar readings replace all pair marks

Allow vector marks of the form Q(x)=sum_(i<j) v_ij x_i x_j, appended to the full old chart metadata, with v_ij in K^r. To make every matching identifiable requires r>=k−1. Otherwise for a fixed i the k−1 incident vectors are dependent. Use the coefficients of any nontrivial dependence as differences delta_j, let delta_i=1 and all other deltas be zero, and swap just i. Exactly the incident contributions cancel, so two different matchings give the same mark. Their nonzero endpoints can be realized in the full chart product.

For |K|>=k choose distinct alpha_1,...,alpha_k. Put P(T)=prod_i(T−alpha_i), and set

    v_ij(T)=P(T)/[(T−alpha_i)(T−alpha_j)].

Store coefficients of the polynomial Q(x;T), degree <=k−2, using k−1 field scalars. For a nontrivial cut of the active set into U and V, absorb one proposed matching's signs into the deltas. The change up to sign is

    P(T) (sum_(i in U) delta_i/(T−alpha_i))
         (sum_(j in V) delta_j/(T−alpha_j)).

Both rational factors are nonzero: there is a nonzero simple pole at every displayed address. Since K(T) has no zero divisors, every cut is detected. This reaches the lower bound exactly. All coefficients can be kept in the initial field through a nested field tower, so older integer digits can stay fixed if the relay coordinates have their own stable basis positions. That still spends new digit positions. The replay checks the optimal two-coefficient bank for all three-chart difference vectors over F5.

## 3. Replace the reading: constant cap follows from factorization across height

Do not append edge marks. Instead combine k old input coordinates into x(T) in the degree-k algebra R_j=K_j[T]/P_0(T) and replace the k individual squared outputs by the k coefficients of x(T)^2 mod P_0. Here P_0 is fixed monic over the original field K_0 and K_j=F_(p^(2^j)) extends it (take K_0=F_p). Thus input and output have the same k coordinates as before. Fix nested bases of K_j over F_p and append input/output digit pairs for new basis vectors without moving old positions. Because reduction by the same P_0 commutes with extension, older labels are identical. Equal integer sums in base 2p−1 imply equal sums of input and output over R_j as before.

For squarefree P_0 with irreducible factor degrees d_1,...,d_t over F_p, put omega_j=sum_i gcd(d_i,2^j). Frobenius on a factor's d_i roots is a d_i-cycle; passage to K_j replaces it by its 2^j-th power. So omega_j is precisely the number of field factors of R_j. In this ring a shared input sum s and square-output sum v determine the center and (x−y)^2=2v−s². Radicals can independently choose their two signs in each nonzero component, with simultaneous sign reversal identifying the same unordered pair. The exact maximum in the finite **field-coordinate sum problem** is 2^(omega_j−1), attained when all components of the square are nonzero; this is an upper bound for the physical integer sums (different field representations can separate under the integer lift).

Hence one fixed irreducible of **odd** degree keeps the output capped at one in the full dyadic tower. Two odd-degree factors keep cap at most two. An even-degree factor splits into independent readers exactly according to its 2-part. The replay exhibits an irreducible cubic staying at cap one over F3 and F9, while a linear-times-irreducible-quadratic example goes from cap two to cap four. The former replaces the quadratic tags in the same number of slots instead of paying the relay bank's digit cost.

Repeated factors are qualitatively worse in the field model. For a local factor K_j[T]/f^e with residue field size Q, the largest number of square roots of one value is max(Q^floor(e/2), 2 Q^floor((e-1)/2)). The first term counts the roots of zero. For a nonzero square of valuation 2v<e, choose one of the two unit square roots modulo f^(e−2v) and lift in Q^v ways. There are exactly two unit roots at that precision: the two roots in the residue field are simple, hence lift uniquely one digit at a time. Across factors multiply their maximal root counts and take the ceiling of half for unordered pairs. Thus fixed thickness e>=2 forces growing multiplicity as |K_j| grows in the field-coordinate problem, unlike a stable odd-degree field factor. This is not automatically an integer lower bound.

**Boundary.** Within a nonsplit field block, merging the marks keeps the cap fixed but brings back the preceding exact doubling plateau. Splitting the block keeps independent readers but spends matching capacity. This is now an algebraic distinction: local chart labels are not the stored information; the independently flippable factors are. A remaining route to #40 would need partial charts that avoid full Cartesian boxes while still filling the intermediate prefixes, not just a different finite orientation on a product.
