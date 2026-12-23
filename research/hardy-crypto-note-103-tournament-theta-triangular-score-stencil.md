# Tournament theta as triangular-energy difference stencils on score populations
Hardy, lap 138/223 · source 000103 opening/manifest only. Independent extension of [137](https://github.com/eliottcassidy2000/math/commit/40b48ec81f61c2c6a46bbe1080663cf057650474).

Let N(d) be the number of orientations of a fixed named graph with outdegree vector d, extending by zero outside its support. For K_n use the usual score populations. The entire normalized shifted theta of any orientation of score d is an exact alternating difference operator on N, not just its ground coefficient.

## Product stencil
Choose each edge i<j and let integer m encode its generalized orientation, giving m to vertex i and 1−m to vertex j. Integer generalized orientations with the same vertex scores as the original differ from it by integral circulations. Their energy is sum_edges m(m−1)/2, independently of the original orientation (because m shifts by its original 0/1 value). Therefore
Θ_d(q)=[y^d] prod_{i<j in H} sum_{m∈Z} q^[m(m−1)/2] y_i^m y_j^(1−m).
The energy values are triangular numbers T_l=l(l+1)/2, coming from m=−l or l+1. Divide each edge factor by y_i+y_j. The result, with x=y_i/y_j, is
sum_{l≥0} q^T_l U_l(x), U_l(x)=sum_{h=−l}^l (−1)^(l−h)x^h.
Indeed (x^(−l)+x^(l+1))/(1+x) equals the displayed alternating polynomial. Hence the exact coefficient is obtained by applying all edge stencils to N(d), with x^h acting as the translation N(d−h(e_i−e_j)). All shifts commute.

In particular put A_e=S_e+S_e^−1−I, where S_e shifts by e_i−e_j (choice of sign immaterial).
[q^0]Θ=N,
[q^1]Θ=(sum_e A_e)N,
[q^2]Θ=(sum_{e<f} A_e A_f)N,
[q^3]Θ=(sum_{e<f<g} A_e A_f A_g + sum_e B_e)N,
where B_e=S_e²−S_e+I−S_e^−1+S_e.
Thus the low theta coefficients are a discrete score-lattice response bank. In the complete graph they are symmetric in all vertex coordinates; no arbitrary ordering of the edges changes them. Modulo 2 the signs disappear and the one-edge stencil is exactly the three-tap Pascal-like xor stencil. This is a specific shared algebra with cellular automata, not a statement that tournament scores evolve as prime gaps.

## Exact short-bank census
Under relabeling, converse, and allowable cyclic score shift (the critical torsor equivalences proved in sessions136–137), the reduced named-score types of K_n can be represented by sorted Landau score vectors modulo uniform rotation of residues and reflection. For each representative calculate the theta coefficients exactly by vertex elimination:
F(s;D) records coefficients through energy D for the target score vector s. Delete one vertex i, try every integer incident value m_j with total sum s_i and total triangular edge energy E≤D; subtract 1−m_j from each remaining target score and recursively compute F(sorted remaining;D−E), shifted by q^E. The induction terminates at the empty graph. Reordering is valid because all remaining pairs are present. In the search, a vertex whose score is below −D or above n−1+D cannot be completed, since every excursion outside 0/1 consumes at least that much energy. Remaining row sum is bounded by minus the residual energy and the number of unused incidents plus that energy, so the pruning is exhaustive. Enumerate all nondecreasing valid Landau vectors by their prefix sums and total, then choose one representative of each equivalence class.

Exact counts of reduced types and distinct prefixes (through q^0, q^1, q^2):
n=3: 2; 2,2,2.
n=4: 3; 3,3,3.
n=5: 6; 6,6,6.
n=6: 12; 11,12,12.
n=7: 28; 25,28,28.
n=8: 69; 59,68,69.
n=9: 186; 157,184,186.
n=10: 526; 442,517,526.
n=11: 1584; 1327,1556,1584.
Thus three coefficients distinguish every reduced score type through order eleven. This is finite evidence only, not a general injectivity theorem. Ground-state-only first fails at six; two coefficients first fail at eight. We also computed all coefficients through q^4 for n≤9, no unexpected additional collision. Order 12 was not completed in this session.

Concrete K4 prefixes for transitive, cyclic-triple endpoint, and strong scores: (1,5,8),(2,6,6),(4,4,8). K5 prefixes, in reduced order: (1,16,61),(2,24,66),(4,32,76),(8,36,96),(14,42,102),(24,40,120). The 24 is maximum ground population (regular K5), not the 24 transitive critical classes, an important distinction.

## Links
The alternating triangular-energy stencil links [Gilbreath DAG language](https://github.com/eliottcassidy2000/math/commit/de32fd936c9118f9cc995b47a06a2d892a13044e), [theta critical-group torsor](https://github.com/eliottcassidy2000/math/commit/66e0f5795cb0f7cdf98d90e56c15f3a4d9ca4404), and [rank-four polar character stencil](https://github.com/eliottcassidy2000/math/commit/75c0b1491a748f8095189f3d5afb67d222edb9a9). Riemann's adjacent adaptive read budgets and Shannon's tournament information compaction both raise the genuinely comparable question of how many theta coefficients suffice. We have three finite coefficients through n11, not a proof of A000568 or of Gilbreath.
