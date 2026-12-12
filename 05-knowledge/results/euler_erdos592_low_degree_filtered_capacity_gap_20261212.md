# Degree-filtered clustering improves the explicit full-Darby gap to 10⁻¹³

Combine [Gauss's stability and fan tent](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d) with [Shannon's consistent representative order](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954). The new move is to pay the unmatched-anchor cost separately on atypically low-degree tags. It makes the cluster edit O(s log(1/s)), rather than O(sqrt(s)), before balancing. The resulting explicit bound for uniform triangle-free edge retention on full Darby is 28/43 − 10⁻¹³. No practical finite diagram size is implied; Erdős #592 remains open.

## The unmatched edge has to sit on a low-degree tag or survive many trials

In Gauss's notation after compression let U be the complement of the undirected Ferrers support, t=sqrt(s), where s is the original supporting-line defect. Assume 0<s≤10⁻⁸. The original arguments give mean complement degree at least 1/4−72s, variance at most 9s, and complement open-wedge mass P≤18s. The measure of d_U<1/8 is at most 600s by Chebyshev, since (1/8−72s)²>9/600.

In the random-anchor clustering, the bound for unmatched U-edges is ∫ d_U(x)(1−d_U(x))^k dx. On d_U<1/8 this is at most 75s, and on d_U≥1/8 it is at most exp(−k/8). Choose k=ceil(8 log(1/s)). The usual 3kP error for a false link or inconsistent cluster then gives a complete multipartite approximation with distance

    B ≤ [432 log(1/s)+130] s ≤ 0.81 t.

The last bound uses monotonicity of t log(1/t) over 0<t≤10⁻⁴; at the endpoint log(10⁸)<8·2.303. In particular the true small-s gain is logarithmically corrected *linear*, even though we use a uniform square-root bound for the remaining steps.

## Balance only after ordering the representative tags

The size-biased mean deviation from 1/K is at most ξ=B+3t+72s≤3.818t, for the nearest K in {3,4}. As in Gauss, the part-count error for parts at least 1/(2K) is at most 4K² ξ<1, so there are exactly K. Each such part has mass at least 1/K−2K ξ>.246. The total deficit of the good parts is at most ξ/.246<16t, by charging each deficit to its original part mass. Moving the small parts and surplus into the deficits needs exactly that total deficit; only rows or columns of moved sites need editing.

Orient the clustered board by original rank, edit cost B/2. Its induced two-path mass is at most 2B by telescoping from the transitive Ferrers kernel. Choose one representative per good part and order the parts by these representatives. As in Shannon, the conditional variances bound the expected cross-rectangle edit by 4/(min good mass) times the induced path mass. This procedure produces a whole order, so there is no cycle test. After balancing the ordered parts the edit from the Ferrers orientation is at most

    B/2 + 8B/.246 + 32t < 59t.

Deleting the above-diagonal cells in the first compression cost at most 18s/7. Quantile sorting therefore bounds the original degree error by 60t; the usual row-price argument gives total directed edit at most 8(s+180t)≤1450t. The zero-slack case is the same exact rigidity used by Gauss.

## Plug into the same nested test

For proposed retention e−δ, the pinned nested reduction gives mean slack M≤43δ/18 for each ordinary cone. On s≤10⁻⁸ the bound just obtained applies. On the other seeds charge edit 1. Thus mean edit ε≤1450 sqrt(M)+10⁸ M by Jensen and Markov. Gauss's tent comparison on the actual shared fan requires

    1/86 ≤ (41/3)δ + 13ε.

At δ=10⁻¹³, sqrt(M)<5·10⁻⁷ and 10⁸ M<24·10⁻⁶, so ε<.000749. The right side is less than 1/86. The inherited compactness argument then rules out the threshold on some actual finite nested diagram.

Receipt: do not choose k≈1/sqrt(s) simply from the raw unmatched bound 1/(k+1). The degree concentration already contained in the Goodman identity makes a logarithmic number of anchor trials sufficient on the typical region. The remaining square-root cost is principally the balancing of part sizes.
