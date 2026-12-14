# A square center sum forces a cross-family height penalty

Consider two distinct prescribed center labels \(C_1,C_2\) with \(C_1+C_2=d^2\), and permit the edge between the centers in the prescribed core. Attach \(r_1,r_2\) subdivided arms, requiring no unintended edges between their port vertices. Let \(H\) be the largest label, \(M=\lfloor\sqrt{H+\max(C_1,C_2)}\rfloor\). Then
\[
 r_1+r_2\le (8/5+o(1))M.
\]
If \(\gcd(d,6)=1\), the stronger bound is \((4/3+o(1))M\). In particular the height for two equal families of \(r\) arms is at least \((25/16-o(1))r^2\), or \((9/4-o(1))r^2\) in the coprime case. These are lower bounds; they complement the [coefficient-one construction for nonsquare pairwise sums](https://github.com/eliottcassidy2000/math/blob/8cf824d4d9a4716432b16820c81986376fa23b74/research/square_sum_named_nonsquare_center_star_forest_sharp_one_20261214.md) and its [independent proof](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md).

## Physical affine edges

For \(\sigma\in\{+1,-1\}\) the identity is
\[
 (3k+2\sigma d)^2+(4k+\sigma d)^2-d^2=(5k+2\sigma d)^2 .
\]
It obstructs a cross-family port pair. On the uncolored root set orient the affine edge from \(a=3k+2\sigma d\) to \(b=4k+\sigma d\), so
\[
                         b=(4a-5\sigma d)/3 .
\]
Discard a fixed prefix beyond which each map is increasing in the sense \(b>a\).

With one sign, each root has at most one outgoing and one incoming edge. With both signs the same is true if \(\gcd(d,6)=1\): the two starting congruences \(a\equiv\pm2d\pmod3\) are distinct, as are the two landing congruences \(b\equiv\pm d\pmod4\). Therefore the displayed subgraph is a disjoint union of directed paths. Other physical conflicts are irrelevant for this lower bound.

## Exact asymptotic matching of the displayed subgraph

A fixed word of \(j\) signs imposes exactly one starting class modulo \(3^j\). This follows by successive inversion, or by writing the last numerator as \(4^j a\) plus the fixed sign-dependent offset and noting that integrality of the last quotient forces integrality at every preceding step. The last root is \((4/3)^j a+O_{d,j}(1)\), and strict growth means the endpoint cutoff suffices for the whole chain. Thus each fixed word supplies \(M/4^j+O_{d,j}(1)\) directed \(j\)-edge strings.

Write \(N_j\) for the number of \(j\)-edge strings in the union of paths. In an \(l\)-edge path the maximum matching is \(\lfloor(l+1)/2\rfloor\), exactly the alternating sum of \((l-j+1)_+\) over \(j\ge1\). Hence the matching number of this graph is \(N_1-N_2+N_3-\cdots\), bounded above and below by its successive odd and even partial sums. For one sign, \(N_j/M\to4^{-j}\) for each fixed \(j\); for both signs it tends to \(2^{-j}\). Taking the cutoff limit first and then the truncation limit gives matching densities \(1/5\) and \(1/3\), respectively.

Now use the two **named copies** of the root line, one for each center. Each physical affine path splits into two disjoint copies in the bipartite port-conflict graph, with alternating family labels along each copy. Its matching size doubles. Hence an admissible pair of port sets must omit, from the \(2M\) available family-root slots, at least \((2/5-o(1))M\) or \((2/3-o(1))M\), respectively. This proves the stated bounds. Unlike the same-center matching problem, the doubling here is legitimate because the nodes are different named port slots even when their root index agrees.

For example take centers 2 and 7, whose sum is 9 and whose core adjacency must be retained. Their own doubled centers need not satisfy any nonsquare assumption for this bound. This example of a square sum has \(d=3\), so only the one-sign conclusion is claimed. An example with the stronger coprime result is centers 3 and 22, whose sum is 25.
