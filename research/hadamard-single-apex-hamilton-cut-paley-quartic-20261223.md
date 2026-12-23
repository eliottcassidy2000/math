# Lap 82: exact weighted-cut law for the one-apex Chan–Pak family

Cursor 000021-shannonkem-from-random-codes; operational source excluded. Independent directed graph mathematics. Three roots: [chorded cap Hamilton gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-cap-balanced-fibers-cospectral-hamilton-gap.md), [cyclic simplex metric](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-simplex-metric-versus-hamiltonian-path-count.md), [colored partition palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/colored-partition-palette-budget-fixed-and-logarithmic-queries.md).

Let H(T) be the number of directed Hamilton paths (empty tournament H=1). For each ordered pair distinct i,j in T define w_ij by summing over all simple directed i→j paths of ODD edge length, each weighted by H of the induced subtournament on unused vertices. Adjoin a new apex with x_i=1 if it beats i. Then
  H(T+x)=H(T)+2 sum_(i≠j) w_ij x_i(1−x_j).
This is exact for all apex masks, not a low-order approximation.

Proof via a squarefree generating ring Q[z_i]/(z_i²). Put Z=diag(z_i), A adjacency, and P=sum_S H(T[S])prod_(i∈S) z_i. The geometric matrix series gives P=1+1^T(I−ZA)^−1 Z1. Matrix determinant lemma gives det(I−ZA+ZJ)/det(I−ZA)=prod_i(1+z_i) det(I+ZA^T)/det(I−ZA), because J=A+A^T+I and (I+Z)^−1 Z=Z. Principal-minor expansion makes det(I+ZA^T)=det(I+ZA). Expanding formal log determinants, the difference is twice the sum of monomials of directed simple odd cycles (length≥3); repeated vertices vanish in the ring. Exponentiate: P=prod_i(1+z_i) times the generating sum of sets of pairwise disjoint odd directed cycles with coefficient 2^(number of cycles). This is the odd-cycle expansion for H. In T+x either no chosen cycle contains the apex, giving H(T), or exactly one does. Removing the apex from it leaves a directed odd-edge-length simple path i→j, with x_i=1 and x_j=0; the unused vertices contribute H of their subtournament. This proves the formula.

In a vertex-transitive base, w has equal weighted outgoing and incoming totals at every vertex (both totals are constant and their sums equal). Consequently each directed cut has exactly half the weight of its symmetrized cut. Write W_ij=w_ij+w_ji; then
   H(T+x)=H(T)+sum_{unordered separated pairs ij} W_ij.
In an ARC-transitive base every W is the same integer W, giving EXACTLY H(T)+W k(n−k), k=|x|. Hence asymmetrizing one apex above Paley(q) yields at most (q+1)/2 distinct counts, no matter how many orientation masks. This is a rigorous compression barrier complementing Gauss's branching ternary barrier.

For adjacent-quartic F_q (including 125), translations and multipliers in the fourth powers are automorphisms; their unordered pair orbits are exactly η(j−i)=±1. Thus two integer weights W_+,W_- suffice: H(T)+W_- k(n−k)+(W_+−W_-)C_+(S), where C_+ is the separated-pair count in the quadratic-residue graph. There are only O(q³) possible counts (sum over k of 1+k(q−k)), regardless of exponential number of apex masks. The extra statistic must be an actual named quadratic cut, not merely the arc variance.

Small exact replay by subset DP dp[S,i]=sum_(j∈S−i, j→i) dp[S−i,j]; initialize singleton at one. Using one marked apex and two marked apex out-neighbors identifies the W's from W_ij=(2H_single−H_pair−H_base)/2. Results:
|base|H|single mask|pair difference 1|pair difference 2|W1|W2|
|---|---:|---:|---:|---:|---:|---:|
|3|3|5|5|5|1|1|
|7|189|423|579|579|39|39|
|11|95095|239305|354673|354673|14421|14421|
|13|3703011|9627837|14583323|14547061|484670|502801|
For 3,7,11 use square differences, for 13 the quartic D={1,3,7,8,9,11}; 1 is square and 2 nonsquare at 13. This exact result does not determine H of the bases from spectral data and does not settle Chan–Pak.
