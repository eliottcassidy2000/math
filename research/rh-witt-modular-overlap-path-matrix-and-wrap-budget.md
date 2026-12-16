# Exact modular overlap budget for Witt tap pairs

Start with the [integer obstruction and mod-2 example](https://github.com/eliottcassidy2000/math/blob/857abb53d1973de39787cea2edf3095584682c1f/research/rh-witt-raw-tap-vertex-sharing-determinant-obstruction.md). This gives the exact local repair at any modulus and a matrix equation for simultaneous repairs on named taps.

## The path matrix preserves all interaction orders

Let A_0 be the adjacency of the acyclic baseline, and let each optional directed tap go from a named tail to a named head. Over any commutative coefficient ring, put M=I−z A_0. Its determinant is 1 and its inverse is the finite path sum (I−z A_0)^(-1)=Σ_(l≥0)z^l A_0^l. With x_i the scalar on the optional tap i, the matrix determinant lemma gives
    det(I−z A(x)) = det(I−diag(x_i) H(z)).
Here H_(i,j)(z) is z times the path polynomial from head i to tail j, up to transposing the full matrix if adjacency uses the opposite convention. The initial z charges the tap itself. This identity is a polynomial identity, valid integrally and after reduction. In particular the coefficient of the squarefree monomial ∏_(i∈I)x_i is (−1)^|I| det H[I,I].

If the target singleton factor is 1−x_i c_i z^(Li), then all taps work independently iff the corresponding principal minors equal the products of their singleton diagonals, through degree LD. This condition also holds if independence was specified only for the 0/1 tap settings: Boolean inclusion–exclusion extracts each squarefree coefficient without division. For two taps the exact obstruction is the path product H_(i,j) H_(j,i), not either off-diagonal path polynomial alone. A higher-order obstruction can remain even after every pair works, e.g. an off-diagonal directed three-cycle of unit path terms with no reverse edges. Its product contributes to the three-by-three principal minor although all two-by-two diagonals give the required products. As with the [phase bank](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md), keeping pairwise compatibility need not preserve the higher-order operation.

## The exact first wrap when all singleton cycles overlap

Fix modulus m>1 and singleton cycle counts c_i,c_j>0. At degree i+j let X be the number of disjoint pairs and Y the number of simple cycles using both taps. When all singleton cycles intersect, X=0, so modular independence requires
    Y ≡ −c_i c_j (mod m).
The exact least nonnegative Y is w, the residue of −c_i c_j in [0,m). In particular for one cycle on each side it costs m−1 mixed cycles; modulo p^k, if c_i c_j=p^v with 0≤v<k, it costs p^k−p^v. More generally the deficit is c_i c_j−X+Y. If there is any overlap or any mixed cycle and modular independence holds, this positive deficit is at least m. Thus a bound below one wrap on the sum of lost disjoint pairs and new mixed cycles is sufficient to recover the integer disjointness theorem from modular data.

That exact count is attainable for a pair without proliferating the number of vertices by m. For the two-tap layout of the linked mod-2 example, take an acyclic baseline with center x, optional arcs a→b and c→d, and private baseline paths b→x, d→x, x→a, x→c, b→c. In units where one tap has length 1, prescribe lengths
    b→x, d→x: U;
    x→a: Li−1−U; x→c: Lj−1−U;
    b→c: Lj−1.
Choose U≡L−1 mod L, and L large enough (a constant times 1+log₂(m+c_i+c_j) suffices) to fit equal-length binary digit ladders on these paths, with padding. Reproduce c_i copies by path multiplicity on b→x, c_j on x→c, and w on b→c; keep the other path multiplicities one. A count zero means no path. These replacements may share endpoints but all interiors are private. Both singleton kinds still pass x, so X=0. Each simple mixed cycle must use b→c and d→x→a, never b→x, since using x again would repeat a vertex. There are exactly w of these, of total length L(i+j). All other simple cycles are the singleton cycles. Thus the exact integral determinant is 1−c_i t^i−c_j t^j−w t^(i+j), and it realizes the required product mod m. This uses O((i+j)L) vertices with the unweighted digit ladders, and preserves independent physical switches for the two named taps. It proves sharpness in the mixed-cycle count, not an improvement over separate rails in the vertex budget.

The path matrix supplies a way to search for genuine modular size improvements: exploit wrap in selected principal minors while keeping the common paths short. It does not claim such a global compression, or transfer Le Blanc's tensor-height bound.
