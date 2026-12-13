# The prime budget for optimal Catalan signed classes

2026-12-13. Start from the [composite-modulus atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/8ed42a98c95524394f17b727f0ad070fd09df36e/abstract-concepts/catalan-composite-modulus-two-signed-classes.md) and the [central width lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-residue-minimum-frustration.md). This is the number of loose edges in the central Catalan chart, not their summed real loss or unrestricted Erdős #600.

Let q be odd, let W be the required mass residue, and put m = #{p | q : v_p(W) < v_p(q)}. If m = 0, all-zero labels are optimal. Otherwise **some optimum uses at most floor((m+2)/3) opposite nonzero pairs**. In particular one pair suffices through three relevant primes. The known 1155 construction is therefore minimal in the number of distinct prime factors and in the size of an odd modulus that can force two pairs. There is no uniform bound independent of q.

## Compress an optimal labeling

Partition its nonzero labels into pairs ±r_j and let a_j be the signed number of vertices in class j. Thus W = Σ a_j r_j modulo q. For each relevant prime p at least one class has v_p(a_j) ≤ v_p(W). Keep an inclusion-minimal set of b classes covering all relevant primes by this criterion. Each retained class has a private prime covered by no other retained class; choose b distinct such primes.

Let k = floor((m−b)/2)+1. Independently for each retained class j choose a signed color uniformly from ±1,…,±k. Its old + vertices will receive s_j R_{c_j}, its − vertices the opposite, and all unretained vertices receive zero. For each p, divide all retained coefficients by p^{min_j v_p(a_j)} and reduce mod p. One chosen coefficient is nonzero. Conditional on the colors and signs of all other classes, the contribution of that coefficient to the k-vector of color sums is one of 2k distinct vectors over F_p: odd characteristic is essential. At most one kills the whole row. Each private row is nonzero automatically because exactly one normalized coefficient survives. The probability some other row is killed is at most (m−b)/(2k)<1. So choose a coloring with all rows nonzero.

Write B_i = Σ_{j:c_j=i} s_j a_j. At every relevant p, some B_i has valuation ≤ v_p(W). At irrelevant primes the gcd criterion is automatic. Hence gcd(q,B_1,…,B_k) divides W, and Σ B_i R_i = W has a solution modulo q. No previously tight edge becomes loose: its old residues were opposite in the same class or both zero. Thus the new assignment is optimal. The b distinct classes were also directly feasible by the same gcd criterion before grouping. With h = min(b,k), we have m ≥ b+2(h−1) ≥ 3h−2, proving the stated bound.

## No uniform bound: build k private bridges

For any k≥2 use an anchor and k branches, each a complete bipartite block with both sides of size ≥k+1. Join each branch to the anchor by one bridge between opposite colors. Give branch i signed imbalance d_i and the anchor imbalance −Σd_i. With at most k loose edges each block is connected by its tight edges, by its edge connectivity. In the bipartition gauge let t_0 be the anchor value and t_i the branch values; write x_i=t_i−t_0 and x_0=0. The mass reads Σ d_i x_i=1 modulo q. An odd prime is spent once per test below, and q is their squarefree product. At each assigned prime set the residue vector (d_1,…,d_k) to the coefficients of that test; choose integral imbalances by CRT. Each test then has to equal 1 modulo its own prime, so the left side cannot be zero modulo q.

* For each i>0 test x_i. These k private reads force all k bridges loose.
* For each 1≤i<j≤k test x_i−x_j. Together with the private reads, all k+1 values t_i are distinct.
* For every two disjoint unordered pairs of indices, test x_i+x_j−x_l−x_h. This forbids two different opposite pairs among the t_i.
* For each pair and an index outside that pair test x_i+x_j−2x_l. This forbids an opposite pair together with a zero elsewhere.

All test forms are nonzero as forms in x_1,…,x_k, even if one index is the anchor. The upper bound k loose edges is attainable: solve the one nonzero row at every prime and combine the x_i by CRT. At any optimum the k+1 gauge values are distinct, with at most one opposite pair, or at most one zero, but not both. They therefore represent at least k distinct nonzero opposite classes. Gauge signs do not change the count, and the k upper bound on this example is attained by taking t_0=0. The number of primes used is at most k + binom(k,2) + 3 binom(k+1,4) + 3 binom(k+1,3). This is an explicit polynomial-size list of tests, not an optimal prime budget.

The shore is bipartite and the central lift gives actual nearby widths at sufficiently large prescribed total in the mass class 1. None of these prime tests is an assertion about a global extremal graph for #600.

## Archive draws

* [LRC support-minimal twist detector](https://github.com/eliottcassidy2000/math/blob/db9559f80627998d27f08c4dc13f561fa4b0321c/01-canon/theorems/THM-3665-lrc-support-minimal-three-twist-target-detector.md): one sparse witness can carry a whole column; here singleton prime rows survive every signed coloring.
* [Ramanujan witness torsion](https://github.com/eliottcassidy2000/math/blob/3b089550826c8d2045fdebccc593c6b3767d71fe/01-canon/theorems/THM-883-body-weighted-ramanujan-expansion.md): the relevant witnesses can be fewer than the ambient prime factors; normalize separately for each surviving layer.
* [Skew-Sylvester tournament doubling](https://github.com/eliottcassidy2000/math/blob/db9559f80627998d27f08c4dc13f561fa4b0321c/01-canon/theorems/THM-447-skew-sylvester-doubling.md): signs are meaningful inside a shared block. Here signed recoloring preserves a tight edge within each original class, without a tournament equivalence.

Sanity check: an independent enumeration found an admissible signed coloring on 2,520 generated prime-row banks with b≤7, m≤12, including b singleton rows. The probabilistic argument proves the unrestricted statement.
