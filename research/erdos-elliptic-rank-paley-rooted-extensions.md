# Elliptic Frobenius from four-vertex extensions, and a rank-blind family

The [prior root-triangle dictionary](../05-knowledge/results/nim39_fraction_dynamics_20261210/ELLIPTIC-ODD-TOURNAMENTS.md) reads the local group order modulo 8. The [marked prime-line dictionary](../05-knowledge/results/tournament_dictionary_paley_subfield_elliptic_trace_20261211.md) reads exact traces for irreducible cubics from Paley(p³). Here is the complementary split-cubic construction on just p vertices: the three roots are persistent names, and the levels 3→4 of the tournament extension graph give the entire good Euler factor. This is a local dictionary, not a proof or validation of the [December 19 BSD rank manuscript](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026).

## Exact flags

Take an odd prime p and three distinct roots R={r1,r2,r3} in F_p. Set E_R:y²=∏(x−r_i) and s(u,v)=χ(v−u), with χ(0)=0. For p≡3 mod 4, write u→v when s=+1 (the opposite convention to the prior root-triangle note; cyclic versus transitive is unchanged). Let U count common out-neighbors of all three roots and I common in-neighbors, both outside R. Then

    a_p(E_R) = 4(I−U),      L_p(E_R,s)^(-1) = 1−a_p p^(-s)+p^(1−2s).

Indeed the point count gives −a_p=Σ_x ∏_i s(r_i,x). On x outside R with signs z_i, the difference of the all-plus and all-minus indicators is (z1+z2+z3+z1z2z3)/4. Summed over x, the three linear terms cancel: each row sums to zero over F_p, and the skew internal entries cancel in pairs. The cubic terms vanish at root positions, so the all-plus/all-minus difference reads their entire sum. These are two rooted four-vertex flags: the fourth vertex is a sink or source relative to the marked triangle.

More precisely put ε∈{±1}³, and let N_ε count extensions of that sign. Walsh expansion gives

    8 N_ε = p−3 + Σ_i ε_i M_i + Σ_(i<j) ε_i ε_j M_ij − ε1ε2ε3 a_p,
    M_i = −Σ_(j≠i) s(r_i,r_j),
    M_ij = −1 − s(r_i,r_k)s(r_j,r_k)   ({i,j,k}={1,2,3}).

The pair sum over the whole field is −1: for distinct a,b, the change t=(x−a)/(x−b) bijects F_p\{b} with F_p\{1}, and the character product becomes χ(t). The third root is the only removed nonzero summand. Thus for a fixed oriented triangle and p, the eight-entry extension vector adds exactly one scalar, in its degree-three Walsh coefficient. Any one *specified* flag count recovers it if the marked triangle is known. At p=11, R={0,1,4} and R'={0,1,5} have identical ordered arc signs (+,+,+) but traces −4 and +4. The old mod-8 read cannot see that distinction.

## Exact square moment from tournament orthogonality

The same flag reading makes sense for any doubly regular tournament of size n: let S have zero diagonal and ±1 off diagonal, with S Sᵀ=nI−J. The row/column sums vanish, so 4(I−U)=−Σ_x∏_(r∈R) S_rx. Its second moment over unordered triples is

    Σ_R [4(I−U)]² = n(n−1)(n−3)(n+1)/6;
    E_R [4(I−U)]² = (n−3)(n+1)/(n−2).

To see it, square the sum and interchange the ordered pair of column indices x,y with the unordered triple. At x=y the third elementary symmetric polynomial of (S_rx²)_r equals C(n−1,3). For x≠y there are n−2 nonzero products S_rx S_ry, all ±1 and summing to −1. Their first three power sums are −1,n−2,−1, so Newton's identity gives e3=(n−3)/2. Adding n diagonal and n(n−1) off-diagonal contributions proves the formula. In the Paley tournament this is an exact second moment for split-cubic traces, complementing the prior moment p for irreducible cubics. It does not assume independence of the three arms.

## What rank does not descend through

The restriction to p≡3 mod 4 loses rank even if the **entire** Paley tournament with the unordered root set marked is retained at every such good prime. Compare E_1:y²=x³−x with E_5:y²=x³−25x. Their rational ranks differ: E_1 has rank zero by Fermat's right-triangle theorem and the congruent-number correspondence; on E_5 the point (25/4,75/8) is nontorsion by Lutz–Nagell. For any odd p≡3 mod 4 with p≠5, exactly one of 5 and −5 is a square. Multiplication by that square is a tournament automorphism carrying {0,±1} to {0,±5}. In fact the curves are isomorphic over that finite field: if u²=±5, then u⁴=25 and (x,y)↦(u²x,u³y) works. No extra rooted flags at those primes can repair this collision. This is about the selected family of primes and unordered root marks, not the full Euler product.

At p≡1 mod 4, use the signed Paley **graph** (a nonedge has sign −1), not a skew tournament. The same Walsh identity works; the cancellation-free two-count formula is a_p=4(I−U)−2Σ_(i<j) χ(r_j−r_i), with I now counting common nonneighbors outside R. At p=13 it separates E_1 and E_5: their point counts are 8 and 20, giving +6 and −6. More generally for a quadratic-times-linear cubic one can keep the single F_p root r and a root α of the quadratic in F_(p²): the kernel product χ_p(x−r)χ_(p²)(x−α) reads the trace by the norm identity, with a graph on the even-degree side. The three splitting types use three rooted legs, a mixed pair, or one cubic-field leg, respectively. These recover local Euler data; the relationship of its analytically continued product to rational rank is the distinct global question addressed by the linked manuscript.

## The manuscript's prime-power input in flag coordinates

In [§1.1 of the BSD rank manuscript](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026), the reciprocal good Euler factor at 1 is #E(F_p)/p. In this dictionary it becomes 1+(1−4(I−U))/p. The Frobenius power sums needed for its weighted prime-power discussion cost no extra local flags: put b_0=2, b_1=4(I−U), and b_k=b_1 b_(k−1)−p b_(k−2). The two characteristic roots of X²−b_1 X+p give this recurrence and #E(F_(p^k))=p^k+1−b_k. In a half-plane of absolute convergence, the good-prime contribution to −L'/L is Σ_(p,k≥1) b_k log(p) p^(−ks). This substitutes rooted counts into that input, not into the paper's global construction of rational points or analytic continuation.

## One named arc repairs the infinite-prime collision in this family

For E_d:y²=x³−d²x with positive squarefree integer d, keep the roles 0 and +d on the marked root set. The sign of just their arc at each good p≡3 mod 4 is χ_p(d), even though the trace at every such prime is zero. This marked stream determines d uniquely in the family: if d and e differ, the real quadratic character of de is nontrivial and independent of the quadratic character of −1. On the units of a common conductor their two signs are therefore uniformly distributed, and Dirichlet's theorem gives density 1/4 among all primes for χ_p(−1)=χ_p(de)=−1. Exactly half of the p≡3 mod 4 primes distinguish the pair by that arc. No uniform finite prefix suffices: for any finite prime list choose a prime d≡1 modulo 4 times their product; it agrees with d=1 on the chosen list.

There is a complementary repair using traces rather than labels. At good p≡1 mod 4 both curves have full rational 2-torsion so a_p≡p+1≡2 mod 4, hence their traces are nonzero. The quadratic twist relation says a_p(E_d)=χ_p(de)a_p(E_e). Thus the sign differs at exactly those good p≡1 mod 4 with χ_p(de)=−1, again density 1/4 among all primes. For d=1,e=5 these are p≡13 or 17 mod 20. The difference between the two repairs is precise: class-three *arcs with the roles kept*, or class-one *traces with the roles forgotten*. This is identification in a fixed twist family, not a procedure for proving the rank equality.

## Verification

Exhaustive direct character counts checked every flag formula and moment at p=3,7,11,19,23,31,43,47,59,67,71,79 (252,640 unordered triples). Direct affine point enumeration plus the point at infinity gives the two p=13 counts.
