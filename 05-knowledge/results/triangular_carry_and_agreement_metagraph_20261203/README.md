# Triangular carries and a class-to-class metagraph kernel

2026-12-03. Continues [Holtz in tournament coordinates](../holtz_tournament_port_pipeline_20261203/README.md), the earlier [A000568 composition audit](../session86_relations_attachment_carriers_20261028/A000568_COMPOSITION.md), [score-sector rigidity](../metagraph_score_sectors_and_wedge_panels_20261203/README.md), and the [agreement-set rigidity of a line](../../../07-reflections/the-line-metagraph-is-rigid-klein-S163.md). This does not settle Chan–Pak or the arithmetic RH estimate.

## 1. A triangular birth budget is not a triangle census

Let a_j=j² R(j⁴). Independent integer rounding with |q_j−a_j|≤1 has discrepancy at most 4 sum_{j≤T} j = 2T(T+1). This is four times the number of comparisons in a tournament on T+1 vertices, grouped into births of j arcs. It is not the number of directed cyclic triangles. Two improvements reflect two different information models.

**Online, persistent rounding.** Start E_0=0 and choose q_j nearest to a_j−E_(j−1)/(4j). Then E_j=E_(j−1)+4j(q_j−a_j) obeys |E_j|≤2j. The unshifted error is at most 1/2+(j−1)/(2j)<1, so the same integer interface is respected. At any specified last stage an adversarial input can put a_j−E_(j−1)/(4j) at a half-integer, forcing discrepancy at least 2j; the bound is worst-case sharp for persistent online choices. By Abel summation the Dirichlet-series rounding error sum (E_j−E_(j−1)) j^(−4s) is holomorphic for Re(s)>1/4; the old absolute summability only gave Re(s)>1/2. This improves the rounding channel, not Holtz's genuine prime-sum estimate nor the quadrature threshold itself.

**Retrospective rounding at one fixed T.** Write a_j=floor(a_j)+f_j. Independent choices of whether to add 1 to the floor give every integer added weight in 0..T(T+1)/2: the polynomial product of (1+z^j) for 1≤j≤T has full support there by induction. Round sum j f_j to the nearest integer and pick the associated subset. The discrepancy is at most 2, and half-integral weighted fractional sums make this sharp. We allow adding 1 even if f_j=0 (the original tolerance is ≤1). These choices need not agree at different T, so this is not a single stream for the Mellin argument.

Literal tournament countermodel: at birth j make the new vertex either a source or a sink relative to all old vertices. Against the reference all-sink history, the reversal count is the sum of the chosen j values. Every gain in the triangular interval occurs, but *every* board remains transitive. They give one unlabeled isomorphism class, one Hamiltonian path, and zero cyclic triangles. Numerical interval coverage is much weaker than class/port realizability. The same loss explains why the rounded Holtz counter does not itself bound prime sums and why a unit correction does not pick a Chan–Pak starting height.

## 2. One generating function for ordinary and self-converse counts

For an odd-part partition lambda=(l_1,...,l_r), let m_l be multiplicities,
    z_lambda = product l^(m_l) m_l!,
    e(lambda) = sum (l_i−1)/2 + sum_(i<j) gcd(l_i,l_j).
Write Z(x;q,u)=sum_lambda x^|lambda| q^e(lambda) u^r/z_lambda. Include the empty partition. With U ordinary A000568 and C self-converse A002785, the exact ordinary generating functions are
    U(x) = Z(x;2,1),
    C(x) = Z(x²;4,1) + x Z(x²;4,2).
The ordinary Burnside sum is classical. For the twist, an anti-permutation can have only even cycles of length 2 mod 4 and at most one fixed point: odd cycles of length at least three have an unchanged internal edge orbit of odd length; a length divisible by four has an antipodal orbit with even length and reversed endpoints. Conversely, on cycles of lengths 2*l_i with odd l_i every compatibility condition holds, including cross orbits. The internal count is sum l_i rather than sum (l_i−1)/2, and cross-orbit numbers double. The denominator gains 2^r from doubling the cycle sizes. A single extra fixed point gains r free orbits, yielding the odd term exactly. Twisted Burnside counts self-converse classes: summing anti-isomorphisms over labelled members of any such class gives n!.

Append a part l to the state (r,e,z_lambda), augment e by (l−1)/2+sum_i gcd(l,l_i), and multiply its denominator by l(m_l+1). The cross energy also has a divisor-lane form
    sum_d phi(d) binom(R_d,2),  R_d=# parts divisible by d.
Consequently an explicit composable multivariate series is exp(u sum_(l odd) q^((l−1)/2) x^l prod_(d|l) y_d/l); multiply each y-monomial by q^(sum_d phi(d) binom(R_d,2)), then set all y_d=1. This presentation evaluates the three desired statistics at different parameters from one append kernel. Earlier repo computations go well beyond this check: the finite reimplementation here checks both sequences and their strong factors through 30 and is not an enumeration record.

There is a second, independent composition. If B is the ordinary nonempty strong series, U=1/(1−B) from the unique ordered strong-component decomposition. If D is the nonempty self-converse strong series, C=U(x²)(1+D(x)) because a self-converse component word is an arbitrary first half, an optional self-converse middle, and the reversed-converse half. Both formulas refine by labels (H,|Aut|): use the formal basis [h,a] with multiplication [h,a][j,b]=[hj,ab]. In the mirrored first half send [h,a] to [h²,a²] as well as x to x². This counts not only nodes but their fibre sizes h/a. Complementing free arcs does not respect the component word, so these scalar compositions do not produce the colored line placement.

## 3. An exact inverse test for colored lines without scanning every tiling

Given fixed representatives A,B of two ordinary classes on n≥3 vertices, choose a relative vertex bijection pi. Form the directed agreement graph with arc i->j iff A has i->j and B has pi(i)->pi(j).

**Agreement kernel.** A bijection contributes iff its agreement graph is a directed Hamiltonian path, using every vertex and having no additional arcs. Normalize this actual path to positional order; all remaining comparisons are opposite. This is exactly one complementary pair of marked tilings in the two classes. Conversely any complementary pair and isomorphisms from the fixed representatives generate such a relative bijection. Since the path determines the normalization uniquely, the number of relative bijections per ordered port pairing is precisely |Aut(A)| |Aut(B)|. Thus divide the accepted bijections by that product; for an unoriented loop at A=B divide once more by two. The blue check in the same test is that reversal of this path is an anti-automorphism of A (then also of B); otherwise count it black. This turns the older line-rigidity observation into a direct kernel indexed by the endpoint classes.

A necessary bound comes before any individual search. For a successful map, writing s,t for the first and last vertices,
    d_A(i)+d_B(pi(i)) = n−1 + [i=s] − [i=t].
Pick s,t and their images u,v. Require the corresponding sums n and n−2, and since n≥3, the direct s,t comparison must disagree. In the remaining vertices, bucket A by d and B by n−1−d. A mismatch excludes that endpoint tuple immediately. Otherwise its contribution to the upper bound on bijections is exactly product_d (bucket_size_d)!. Summing over endpoint choices and dividing by the automorphism product gives a rigorous pair-specific cap (for loops also divide by two). The all-order path recursion sharpens the cap to the exact answer: add one as-yet-unassigned vertex; compare it to all assigned vertices; update the agreement arcs; reject an incoming edge into s, an outgoing edge from t, a second incoming/outgoing edge at any site, or a directed cycle. At the end require exactly n−1 agreements. These conditions force one spanning directed path because all components of an acyclic graph with in/out-degree at most one are paths, including isolated vertices.

The checker constructs representatives from Hamiltonian presentation orbits, calculates every class-pair kernel independently from relative bijections, then compares all colored multiplicities to the ordinary fixed-path mask matching. The diagonal is included in class-pair counts:

| n | All class pairs | Pass endpoint bucket cap | Actual incident pairs | Blue lines | Black lines |
|---|---:|---:|---:|---:|---:|
| 3 | 3 | 1 | 1 | 1 | 0 |
| 4 | 10 | 6 | 4 | 2 | 2 |
| 5 | 78 | 44 | 26 | 8 | 24 |
| 6 | 1596 | 813 | 370 | 32 | 480 |
| 7 | 104196 | 42762 | 12342 | 256 | 16128 |

The exact kernel assigns lines, not merely a degree sequence. A future compressor can coalesce branches only if their pending comparisons and agreement path constraints permit the same continuations; the present version retains the partial bijection and makes no polynomial-time claim. To form the converse-merged metagraph, push the labeled ordinary pairings down by converse. If black lines are further bundled by reflection, use the free two-element reflection orbits rather than forgetting multiplicities. The inherited totals are 2^(m−1) lines and 2^(Omega−1) blue with m=binom(n−1,2), Omega=floor((n−1)^2/4). They are checks, not enough to force the placement. The agreement kernel enforces what a counterfeit with the right degrees can lack.

### Sources and replay
- [A000568](https://oeis.org/A000568/internal) and [A002785](https://oeis.org/A002785)
- [Royle et al., Tournaments and even graphs are equinumerous](https://link.springer.com/article/10.1007/s10801-022-01197-0), for the ordinary odd-permutation Burnside model.
Run node check.js. The order-seven full class-pair comparison is the slow part.
