# Prime-gated Collatz pentagons, sheet signs, and cusp squares

November 30, 2026. The finite short-cycle classifications and the exact two-sheet and cusp laws below are proved under their specified definitions. None assumes existence of degree-57 Moore graph, nor implies a rank-distribution or a general rational periodic-point theorem.

## 1. The two lists are indices, not prime vertices

The lists 1,3,4,7,9,10,… and 1,2,3,5,6,8,11,… are the positive n with 4n+1 prime and 4n−1 prime, respectively. They mark the two values of the quadratic character χ_4 on odd primes. The integers n in those lists need not themselves be prime, nor is 3n±1 necessarily prime. To make the edge question precise, take **odd primes p as vertices**, allow an edge labelled e∈{+1,−1} from p to the odd part F_e(p) of 3p+e only when that odd part is also prime. Vertex 3 has no incoming edges because 3p±1 is never divisible by 3.

There are two different natural sign locks. If the sign is matched to the prime class (e=χ_4(p)), at least two factors of 2 are removed, so F_e(p)≤(3p+1)/4<p. Thus this interpretation of the restriction is **strict descent** and has no cycles, whether we keep all odd outputs or just primes. If the sign is opposite (e=−χ_4(p)), exactly one factor of 2 is removed and F_e(p)≥(3p−1)/2>p. In index coordinates the opposite-sign prime edges are precisely simultaneous primality of

    (4n+1, 6n+1),   or   (4n−1, 6n−1).

Each pair of linear forms is locally admissible: at 2 both are odd, at 3 only one form can vanish, and at any prime ℓ≥5 at most two residue classes are prohibited. Admissibility does not prove infinitely many such edges. This is the precise bridge to the [odd multiplication-table inverse](../collatz_odd_table_weighted_inverse_20261130/README.md): the odd-part/halving mechanism is unchanged, but actual primality is an additional filter beyond any fixed odd modulus.

## 2. Keeping both branches produces three exact prime pentagons

Allow both ± at each prime, still rejecting nonprime targets. The shortest simple cycles are precisely these (start at the minimum, list the signs in traversal order):

| Cycle length | Prime word | Signs | Product |
|---:|---|---|---:|
| 2 | 5,7 | −− | + |
| 5 | 5,7,11,17,13 | −++++ | − |
| 5 | 7,11,17,13,19 | +++−− | + |
| 5 | 11,17,13,19,29 | ++−++ | − |

There are no others of length at most 11, with **no bound assumed on the size of their primes**. In particular there are no loops, and a cycle must cross between the strictly descending and strictly increasing regimes. This finite proof is independent of a prime cutoff: let r be the cycle length, p its least prime (p≥5), k_i the exact halving valuations, and K their sum. The initial step has k_1=1 since it must climb or stay level and 3+1/p<4. Multiplying all ratios along the cycle gives (14/5)^r≤2^K≤(16/5)^r. Enumerate the resulting finite compositions of K and the 2^r sign words. A candidate p is forced by

    (2^K−3^r)p = Σ_i e_i 3^(r−i) 2^(k_1+…+k_(i−1)).

Check divisibility, primality, the exact k_i, and distinctness through the final return. This gives the listed table via the bundled exhaustive replay. A direct short proof for reciprocal prime edges: if the two steps have k=a,b, their equation is (2^(a+b)−9)p=3e+2^a e'. For a+b=2 no prime start is possible, for a+b=3 only the −− pair 5↔7 is possible, and for a+b≥4 the absolute right/left coefficient ratio is at most (3+2^(a+b−1))/(2^(a+b)−9)<2.

## 3. What the involution actually measures

There are two different two-sheet constructions.

1. Literal reflection of the signed integers, (x,e)↦(−x,−e), is an exact equivariance of F_e. But F_e preserves the sign of x for |x|≥3. Thus the ±-integer prime cover is two disconnected copies after recording the *relative* sign e·sgn(x). Reflection alone does not double a period.
2. The **branch-sign lift** uses a separate sheet bit. Follow a + edge in place and a − edge across the sheets. A primitive closed walk C of length r splits into two length-r returns if the product σ(C) of its edge signs is positive, or becomes one primitive return of length 2r if negative. There is no earlier return because C is primitive in the base. A change of sheet names at selected vertices changes adjacent signs but no cycle product. In particular a proposed signing χ_4(p)χ_4(q) is always of this removable type: the two signs at each visited vertex cancel. Prime-class labels alone cannot double a cycle.

For a directed graph with adjacency A and signed adjacency B, the lift diagonalizes on symmetric and antisymmetric sheet functions as A⊕B. Thus

    det(I−u A_lift) = det(I−uA) det(I−uB).

Here zeta is the reciprocal determinant, equivalently the Euler product over primitive closed walks modulo rotation (not necessarily simple). The signed factor replaces the local term (1−u^r) by (1−σ(C)u^r). For undirected nonbacktracking zeta the same proof works on the directed-edge transition system, not on ordinary vertex adjacency.

The seven-prime induced board {5,7,11,13,17,19,29} has exactly the simple cycles in the table. Its unsigned and signed determinant factors are

    1−u²−3u⁵+u⁷,       1−u²+u⁵−u⁷,

respectively. To see the u⁷ term note that only the last pentagon is disjoint from 5↔7; all pentagons meet one another. The determinant expansion uses vertex-disjoint simple cycles, while its Euler product uses all primitive walks. The positive pentagon becomes two pentagons, the negative ones two distinct decagons (one per base pentagon). As undirected **individual cycle graphs** for r≥3, an r-gon has degree 2 and diameter floor(r/2); of the cycles only the pentagon is Moore at diameter 2. Lifting it to a decagon preserves degree but not radius-two optimality. The union of the prime cycles is not itself a Moore graph.

In the [degree-57 branch-ring ledger](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md) the analogous multiplier is a whole permutation P of 56 slots, not just a sign. Traversing one m-branch ring has return determinant det(I−u^m P), whose factors are (1−u^(mℓ)) for the ℓ-cycles of P. Separately its **one-lap cycles with hub detours** give the prior 21/63 identity N_21+N_63=55^21+1; those 63-cycles need not be three-lap permutation returns. The determinant and detour readings retain different information. The repo's [two-sheet Moore obstruction](../moore_two_sheet_returns_and_collatz_20261129/README.md) excludes a simultaneous pairing on every branch commuting with every strip: the antisymmetric leaf block would have dimension 1596, trace 0 and roots 7 and −8, impossible since 15 does not divide 8·1596. This is a restriction on a special chart, not a Moore nonexistence proof. The separate [recent no-involution preprint](https://arxiv.org/abs/2606.29183) studies actual graph automorphisms, not mere local labels or involutive endpoint choices.

## 4. An exact Atkin–Lehner square, not just a comparison of shapes

Let N be squarefree. Index cusps C_c by c|N, with C_N the cusp at infinity. Fricke w_N acts by c↦N/c, and the individual w_p toggle whether p divides c. Geometrically the Fricke involution sends a cyclic isogeny to its dual, so repeating it returns the modular object; it exchanges 0 with infinity. See [Elkies' Fricke notes](https://people.math.harvard.edu/~elkies/M263.12/index.html) and [Ribet on torsion cusps and the involution](https://www.ucl.ac.uk/~ucahmki/ribet.pdf). These are commuting involutions on named cusps, like the two independent switches on a tournament tiling square, not the reflection on positive and negative integers.

There is a useful **integral** readout. For a nontrivial pattern ε_p∈{±1}, set ε(c)=∏_(p|c)ε_p and D_ε=Σ_(c|N)ε(c)[C_c]. It is degree zero and in the ε_p eigenspace of w_p. Define U(z)=∏_(d|N)Δ(dz)^ε(d), with Δ the modular discriminant of weight 12. Its weight is zero since Σ ε(d)=0; it has no interior zeros or poles. At C_c the cusp order of Δ(dz), in the weight-12 local trivialization, is N gcd(c,d)^2/(cd). Indeed factor the scaling matrix times a cusp matrix: if g=gcd(c,d), its first column divided by g is primitive, and completing that column to an SL_2(Z) matrix leaves an upper triangular factor of diagonals g,d/g. Hence the leading Fourier exponent is multiplied by g²/d and the local cusp width is N/c.

The cusp order matrix is the tensor product of [[p,1],[1,p]] over p|N. The ε eigenvector of each factor has eigenvalue p+ε_p. Therefore

    div(U) = (∏_(p|N)(p+ε_p)) D_ε.

This is a direct explicit annihilator in the Jacobian, compatible with Manin–Drinfeld; it is not a claim of exact torsion order. At **level 57=3·19**, the (−,−) square gives C_1−C_3−C_19+C_57, killed by (3−1)(19−1)=36. Its four labels can be marked by the four configurations of two independent [score-neutral tournament switches](../score_neutral_tetrahedral_closure_tapes_20261130/README.md). The signed alternating readout survives where a plain orbit sum forgets it. Level 57 alone says nothing about degree 57 in graph theory. Algebraically the unsigned and signed orbit operators satisfy (1±w)^2=2(1±w); over the integers this is not a direct-sum projection after division by two. That integral factor is one real difference from a binary sign ledger.

## 5. Rational dynamics and rank: a bridge and two limits

In the inherited [quadratic pair calculation](../moore_square_trades_20261129/DYNAMICS.md), an unordered pair transported by x²+c has difference multiplier x+y. At c=−71/48 the three successive rational pair sums are −2,−1/2,−1; their product is −1, and the third iterate exchanges conjugates in Q(√33). The six-cycle projects to three conjugate pairs, exactly the negative-sheet case of Section 3. By contrast at −29/16 the rational three-cycle gives product +1. More generally a Galois involution stabilizing one primitive orbit commutes with the cyclic rotation, so on an odd-period orbit it is trivial, while on an even-period orbit it may be the half-turn. Rationality of an unordered orbit is not rationality of a chosen point. This is why the distinction between the dynamical marked and unmarked curves in [Stoll's period-six argument](https://arxiv.org/abs/0803.2836) matters. The [Poonen classification](https://arxiv.org/abs/math/9512217) is conditional on excluding exact periods at least four in Q, with important individual cases known. The dynamical C_0(m) is not the modular X_0(N) above.

For a weight-two newform with trivial nebentypus, the functional-equation sign is minus its normalized Fricke eigenvalue. In particular the sign of an elliptic L-function separates even and odd analytic vanishing order at the center: sign − forces vanishing, but sign + does not force a nonzero value. Goldfeld predicts that almost all quadratic twists have the *smallest* order permitted by the sign (0 or 1), with half in each class; compare [Kriz–Li](https://web.math.princeton.edu/~dkriz/Goldfeld.pdf). [Katz–Sarnak symmetry](https://empslocal.ex.ac.uk/people/staff/mrwatkin/zeta/katzsarnak.pdf) concerns families and low zeros, not simply assigning balanced local signs. Our prime graph demonstrates the exact finite lesson: a sign character can put an entire primitive factor in the other sector, but to predict how often that happens one needs the distribution of **products around actual returning walks**, not the distribution of local ± labels. No graph spectrum in this note proves Goldfeld.

Run node replay.js for the two index lists, the prime-cycle census independent of height, the exact determinant factors, and the integral cusp square.
