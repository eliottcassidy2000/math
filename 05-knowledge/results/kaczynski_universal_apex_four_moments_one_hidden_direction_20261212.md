# Universal apex cross moments miss exactly one fourth-order direction

Hadamard's [shortened Kerdock bank](https://github.com/eliottcassidy2000/math/commit/f4f9da994edb7de3412f05ee96fc5fb8ab25314f) is sufficient, and Euler's [discrete-distance bounds](https://github.com/eliottcassidy2000/math/commit/7a483bbef253ebbdb67dfaa9be49f19301e3efd2) improve lower bounds for full strength four. This note answers the converse question: exactly which fourth-order data must the **actual** tournament experiment preserve? No assumption of independent contact signs is needed.

**Theorem.** Let n≥4 and let x∈{−1,1}^n record the orientation of a named apex against the n contacts. For a labeled n-vertex tournament T write f_T(x) for the number of directed Hamilton paths after insertion. A probability bank agrees with the fair cube on every f_T and every f_T f_U if and only if:

1. all distinct-coordinate pair and quadruple moments are zero;
2. all singleton and all triple moments have the same value c.

Equivalently, on polynomials of degree at most four its deviation from the fair cube is (c/2) times evaluation at all-plus minus evaluation at all-minus. In particular a single fair singleton, a single fair triple, or complement symmetry upgrades a universal bank to full four-wise independence. So does a second run with one named contact reversed in the coding. This last upgrade does not require adding physical masks: it is the same bank subjected to a second family of queries.

## The actual span of the Hamilton queries

The one-apex path-cover formula has degree at most two: the apex is a path endpoint (one contact), or a path interior vertex (one incoming and one outgoing contact). The all-plus and all-minus masks both give H(T), so each linear coefficient vector sums to zero. We prove that the linear span V of 1 and the f_T is exactly

    span(1, x_i-x_j, x_i x_j : i≠j).

Only relabelings of a transitive core and constants are needed. Reversing its order sends f(x) to f(−x), so we can take the linear and quadratic parts separately, subtracting the constant as needed. The linear part is nonzero: in the [weighted inversion formula](./kaczynski_transitive_apex_binary_clock_density_obstruction_20261212.md), the word 100…0 has value 2^(n−1)+1 and its complement has value 1. The span of the permutations of a nonzero sum-zero vector contains every difference e_i−e_j: subtract the transposition of two unequal entries, and relabel.

Up to a common nonzero factor the quadratic edge coefficients are w_ij=w_|i-j|, where w_1=2 and w_d=2^(d−1) for d≥2. This follows by expanding the weighted inversions, including the adjacent-fall correction, after substituting (1+x_i)/2 for each bit. On positions 1,2,3,4 the double swap difference (Id−(12))(Id−(34)) isolates the rectangle (x_1−x_2)(x_3−x_4) with coefficient w_13−w_14−w_23+w_24=−2. Relabeling yields every rectangle.

Any symmetric test array C orthogonal to these rectangles must satisfy C_ak−C_bk constant in k outside {a,b}. Fix vertex 1. Then C_ij=C_1j+d_i for i,j≠1 distinct, and symmetry forces d_i−C_1i to be one common t. Thus C_ij=u_i+u_j on all off-diagonal entries, with u_1=−t/2 and u_i=C_1i+t/2 otherwise. Pairing this C against a relabeling of w gives the dot product of u with the relabeled row sums of w. The first and second row sums differ by 2^(n−2)−2, which is positive for n≥4. Comparing swaps forces all u_i equal. Pairing against w itself then forces that common value to vanish. This proves the quadratic span.

## Squaring the observation space and auditing the missing direction

Universal agreement is precisely equality of expectation on all products V·V. Each such product has degree ≤4 and equal values at the two constant masks. Conversely V already contains every pair and all singleton differences. Products of disjoint pairs give every quadruple. For three distinct indices, (x_i−x_j)x_ix_k=x_k−x_ix_jx_k, so every triple deviation must equal the shared singleton deviation. These explicit probes characterize the entire orthogonal complement in the truncated moment space: it has dimension one. Reversing a single named coordinate turns the vector of equal singleton moments into one with opposite entries unless c=0, proving the second-chart audit.

The mode is real even for equal-weight integer banks. Start with one copy of every mask, replace the all-minus row with another all-plus row, and keep the row count unchanged. No Hamilton-apex query of **any product order** notices this move: those two masks give exactly the same count for every core. A fair singleton notices it immediately. The theorem says that at product order two there is no other hidden direction **among degree-at-most-four moments**, not that higher-order moments or full row distributions are determined.

## Finite budgets on the two Fibonacci wings

V has dimension n+binom(n,2), so exact cross moments embed its positive definite fair-cube Gram matrix isometrically in the row space. The number N of equally weighted rows is at least that dimension. Also y_i=x_1x_i for i≥2 has strength four: its products of 1,2,3,4 distinct entries become respectively products of 2,2,4,4 distinct x's. Thus on n≥5, N is a multiple of 16. These two consequences give N≥1,552 at n=55 and N≥608 at n=34 for the actual queries, without silently adding the assumption c=0. Euler subsequently proved the stronger [1,600 and 640 bounds even without an audit](https://github.com/eliottcassidy2000/math/commit/e733e44ace2a79f33c79fb8e3af91bf844281487). The exact possible weighted bias is computed in the [follow-up shell law](./kaczynski_apex_hidden_bias_sharp_magnetization_moment_law_20261212.md).

There is also a useful exact restriction on possible bias at finite N. In any four named columns each of the 14 nonconstant words has probability 1/16, while all-plus and all-minus have 1/16±c/2. This is Walsh inversion, since the sum of the singleton and triple characters is (prod(1+x_i)−prod(1−x_i))/2 there. Thus c=2k/N with integer k and |k|≤N/16. If the global all-plus word occurs at least k times for k>0, swapping k such rows to all-minus gives literal strength four, without altering any Hamilton query; the converse sign case is symmetric. This gives an explicit repair when the favored endpoint occurs often enough; the budget bound itself does not need this repair.

Archive lenses: the [ramified Pisano seam](./absolute_pisano_ramified_phase_20261209/README.md) uses a divided difference to recover what two branch evaluations miss; here an ordinary singleton is the missing evaluation. The [ternary Golay carry](./golay_single_carry_three_errors_linear_nonlinear_separation_20261211.md) separates sufficiency from necessity by testing the actual kernel; here that kernel is pinned by the double transposition. The [Lonely Runner Christoffel/Kaczmarz session](https://github.com/eliottcassidy2000/math/commit/5226ae64e6b5928d9e0b131c94f2f3854e4e9ff8) distinguishes what a moment Gram matrix sees from what the full support sees; here the rank is exact, but support rigidity still needs the extra reading. These are finite comparison tools, not a construction of an absolute shtuka or a proof of Chan–Pak.

## All product orders and two-wing gluing

Let P_d be all multilinear polynomials of degree ≤d; cap d at n. For any r≥1, the span of products of at most r Hamilton reads (including the constant) is exactly

    { p ∈ P_(2r) : p(all-plus)=p(all-minus) }.

The inclusion follows from degrees and the endpoint equality. Pair monomials generate each even character on at most 2r contacts using at most r factors from V. For an odd set S of size ≥3, choose i,j in S. The identity

    (x_j − x_i) x_(S without j) = x_S − x_(S without i and j)

has at most r factors: one linear difference and (|S|−1)/2 pair monomials. Telescoping reduces to a singleton difference. This produces every allowable odd difference, proving equality. Thus the first product order recovering the **whole distribution up to an endpoint transfer** is exactly ceil(n/2): below that order at least one higher-degree character is invisible as well (a sufficiently small signed perturbation of the fair cube in that character preserves nonnegativity). Adding a single endpoint-separating expectation at the top order recovers the whole distribution. At every order the anchored quotient y_i=x_1x_i is exactly min(2r,n−1)-wise independent for a universal bank.

For two wings, take their respective degrees d,e (each capped at its wing size), and write V_d=ker(δ_L) in P_d and V_e=ker(δ_R) in P_e, where δ is the difference of endpoint evaluations. Here these d,e are degrees reached by the respective Hamilton product orders, with d,e≥1. If only products of independently chosen allowed queries on both wings are observed, the invisible functionals in the bidegree-(d,e) moment box are exactly

    δ_L ⊗ V_e*   ⊕   V_d* ⊗ δ_R   ⊕   span(δ_L ⊗ δ_R),

where the dual spaces are embedded by requiring them to vanish on a chosen singleton with δ=2 in their wing. This is just the complementary tensor decomposition, so no statistical independence assumption is made about how the two wings are physically paired. In particular fair single-wing audits do **not** eliminate the mixed endpoint mode: the perturbation with signs +,−,−,+ on the four endpoint pairings changes neither marginal nor any ordinary joint Hamilton moment but changes the cross product of two named singleton reads. It can be made as an equal-weight row replacement starting from the joint fair cube, since each of the four joint words initially occurs. After the two families of conditional audits (one named singleton on one side times every allowed query on the other), exactly the mixed mode remains, and one two-singleton query recovers that too. This is the finite two-wing analogue of retaining the overlap defect even after fixing both charts separately.
