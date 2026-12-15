# Nested divisor seams and the half-wheel transport test

Two single-cut laws hide different joint behavior: in the nine-clock, the six Petersen connectivity events are mutually exclusive, but inside any one connected Petersen deletion the arithmetic (7+3) split admits an exact second seam law. On the synchronized Gilbreath wheel, all cuts together reduce the cost to one least-mass half-arc, even for a nonuniform histogram.

## 1. Two Petersen deletions never both stay connected

The [nine-clock seam law](paley-nine-petersen-seam-and-vertex-degree-laws.md) identifies uniform minimal marked repairs with uniform trees of KG(6,2). Let E_i mean that the restriction to duads avoiding label i is connected. Connected induced subsets of a tree have connected intersection if nonempty: the unique path between any two common vertices must lie in both subsets. For i≠j the ambient intersection is KG(4,2), three disjoint edges on six vertices. Thus E_i and E_j cannot both occur. The probability that some deletion stays connected is exactly 6(2/3)^4(2/5)^5, not an independent-trials estimate.

More generally for n≥6, the number of trees of KG(n,2) with E_i and E_j both true is
`tau(KG(n−2,2)) * binom(n−3,2)^(2(n−2)) * binom(n−2,2)`.
Indeed the shared core must itself be a tree; each of the two independent wings must attach each vertex once to that core. This already connects the union, so no edges between the wings can be used. The final vertex {i,j} has neighbors only in the core and attaches once. The obstruction disappears at n=7: KG(5,2) is Petersen and connected.

## 2. The inherited F=U+S dictionary gives a literal subdivided claw

For N=p²qr with distinct primes, use the [archived ten-letter bijection](../05-knowledge/results/trijection_reset_20261020/arithmetic.md): identify proper divisors with pairs of distinct labels from {0,P,Q,R,∞}, and give them the Petersen disjointness adjacency. The three nonsquarefree divisors p²,p²q,p²r are the pairs ∞P,∞Q,∞R. The seven squarefree divisors are the six pairs from {0,P,Q,R} plus ∞0. The prime divisors are already squarefree; the three marked divisors represent the *tagged copy* counted by U, not a disjoint copy of the original prime set.

Write C=∞0, A_i=the pair of the other two elements of {P,Q,R}, B_i=0i and D_i=∞i. The squarefree graph is exactly the subdivided claw C–A_i–B_i. Each D_i has neighbors A_i and B_j for j≠i. Consequently a uniform Petersen tree stays connected on its seven squarefree vertices with probability 3³/2000. Given that event the three marked leaves attach independently and uniformly, with three choices each. The outer nine-clock event still has the separately known probability (2/3)^4(2/5)^5; multiply for these *nested* events since the internal Petersen tree is uniform given the outer event.

For the full inner law, let X count crossing switches between the seven and the three. Its probability generating function is
```
E[x^X] = x^3 (3+2x)/5 * ((3+14x+3x²)/20)^2.
counts at X=3,4,5,6,7,8: 27,270,810,680,195,18 (total 2000).
```
Weight the seam edges by x. In the weighted tree cofactor at C, eliminating the three D_i supplies (3x)^3 and adds on each neighbor triple a clique of edge weight x/3. On the A,B block the residual diagonal blocks are (2+2x/3)I and (1+5x/3)I−(x/3)J; the cross block is (−1+x/3)I−(x/3)J. The constant block has determinant 1+2x/3; the two zero-sum blocks have identical determinant 1+14x/3+x². This proves the polynomial by normalization. Independent exhaustive replay of all nine-edge subsets of the fifteen Petersen edges gives the indicated six counts. This is a statement about the labelled marked graph, not a claim that the arithmetic map preserves multiplication or divisibility.

## 3. Resume the wheel: exact nonuniform half-arc tariff

Start with the [directed wheel transport formula](https://github.com/eliottcassidy2000/each-problem/blob/e4b67cfeeeccf8996988d014ef0f29f5ac3322de/gilbreath/synchronized-wheel-uniform-prime-mass-transport.md) and an odd wheel W with synchronized shift a=(W+1)/2. For a normalized common start/end histogram h, not necessarily uniform, set I_j={j−a+1,…,j} in the cyclic residues. The sharp freely matched cost per move is
```
K_W(h) = a − W min_j h(I_j).
```
The preceding prefix imbalance differs by an additive constant from −h(I_j), because its first difference is h(j−a)−h(j). The mean of h(I_j) is a/W. Attainability for rational h is by minimum flow then cycle decomposition; the individual path may cost more. For an open path of G gaps, append one wheel edge with cost ≤W−1 and use the closed start histogram of length G+1. The actual total is at least (G+1)K_W(h)−(W−1). Thus the least-mass arc is an exact statistic for the matching relaxation at a *measured* common histogram; no assumption on all individual class counts is needed. In particular |K_W(h)−K_W(g)|≤W max_j|h(I_j)−g(I_j)|, which only asks for accuracy on arcs. A cost budget b per move forces every half-arc to carry mass at least (a−b)/W in the closed relaxation.

Prime powers can change this tariff only via uneven lifts. Let R divide W with both odd, write W=mR, and let g be reduction of h mod R. Average h(I_j) over endpoints j with prescribed residue modulo R. Since a_W=((m−1)/2)R+a_R, the average is ((m−1)/2+g(I_(j mod R)))/m. It follows that K_W(h)≥K_R(g), with equality if every fibre is uniformly lifted. The same argument gives an exact equality test: no fine arc may have mass below ((m−1)/2+min g(I))/m. For the odd p²qr board the exponent layer p→p² is therefore invisible to the transport tariff under uniform lifting, even though it is precisely what creates the tagged three in the divisor/Petersen dictionary. This is an explicit contrast, not a tariff bound for a prime histogram we have not measured. Checked uniform lifts and nonuniform monotonicity on wheels through 315; the arc and lifting identities above prove the arbitrary cases.
