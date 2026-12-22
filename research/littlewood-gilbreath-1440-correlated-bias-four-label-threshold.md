# Four checksum labels can beat every trit under correlated bias

The [biased 1440 prefix law](https://github.com/eliottcassidy2000/math/blob/23d7ba82014d952890bf541413db6b64b6445a49/research/fermat-gilbreath-1440-biased-prefix-checksum-law.md) has factorization assumptions. Drop them. In the same [one-erasure product graph](https://github.com/eliottcassidy2000/math/blob/27e9074d38811e918273842ece9ac33865095e6a/research/erdos-1440-erasure-checksum-product-graph-and-optimal-coloring-census.md), take a six-word prior: each word in the center triangle (0,32,34) gets mass ε/3; each word in (1,36,42) gets (1−ε)/3; all others get zero. Require the checksum to protect all 128 words, even those with zero mass. The exact mean optimal prefix length is

    min(1+5ε/3, 4/3+ε/3).

For ε<1/4 four labels attain the optimum and every trit is strictly worse; at ε>=1/4 a trit attains it.

The three marked leaves are pairwise nonadjacent and match the three distinct center roles one for one. Their base addresses are 1,4,8; the roles are 0,32,34 in that order. The underlying marked star, rather than just the mass of the triangle side, is the constraint.

If a short (length-one) class takes all three leaves, it cannot take any center role. The three center roles need three distinct strings in the other half of the binary prefix tree. Their shortest possible lengths sum to 2+3+3, giving mean >=1+5ε/3. Put the three leaves in a new color with code 0 and retain any proper trit coloring on the remaining graph with codes 10,110,111. This attains the bound.

If no short class takes all three leaves, any short label has mass at most 2(1−ε)/3+ε/3. A triangle requires three labels, so there is at most one short label and all other labels have length at least two. The mean is >=4/3+ε/3. To attain it, on the triangle side set color(j,u)=j+f(u) mod 3, numbering the triangle roles as j=0,1,2. Set f=1 on the center's parity shore, f(1)=0, f(4)=2, and f=0 or 2 on the remaining opposite-shore vertices. The base P4 Cartesian Q3 is bipartite. This is a proper coloring and color 0 takes the first two leaves and the third center role. Color the separate five-cube by binary parity, then use code lengths 1,2,2.

A trit can never put all three leaves on its short codeword, since then none of the three center vertices can use that label. The strict advantage persists for fixed ε<1/4 under a sufficiently small mixture with the uniform law: all ternary means are bounded below by the prior weight on the six-point source times its optimal ternary cost, while the exhibited four-label code has length at most three everywhere. This is a correlated synthetic prior, not a claim about frequencies of actual prime windows.
