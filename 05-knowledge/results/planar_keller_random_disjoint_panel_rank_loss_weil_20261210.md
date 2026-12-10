# Sharp finite-field rank-loss probability for disjoint omission panels

**Status:** PROVED for the linear boundary-obstruction readings. This is not an extension theorem in positive characteristic, nor a resolution of the planar Jacobian conjecture.

The [optimal boundary panel](planar_keller_optimal_restriction_panel_weil_20261210.md) shows that for ten concurrent lines, omitting five disjoint pairs can give rank three or five depending on their positions. The failure is thin, and has an exact leading probability.

Fix m≥5. Choose 2m pairwise distinct finite slopes uniformly in F_p, for p→∞, and group them into m fixed labeled pairs. Test all lines except one pair in each reading. The degree-four dual omission products fail to span the binary quartics with probability
```
p^(4−m) (1 + O_m(p^−1/2)).
```
In particular a randomly placed five-pair panel fails with probability asymptotic to 1/p, while adding a sixth disjoint reading together with its two new lines changes the probability to asymptotic to 1/p². In the gradient quotient the quartics have no relations, and the colon and pairing arguments from the previous note work in these fixed degrees for p>2m. This identifies the rank in the finite-field obstruction problem without assuming the earlier characteristic-zero formal determinant correction extends to such fields.

## Dual curve family

Write the row for a pair (a,b) as the coefficients of (x−ay)²(x−by)². A projective dual hyperplane is described by λ∈P⁴(F_p); with harmless diagonal rescaling of its coordinates the condition for a pair is
```
F_λ(a,b)= λ₀ + λ₁(a+b) + λ₂(a²+4ab+b²)
                    + λ₃ ab(a+b) + λ₄ a²b² = 0.
```
Distinct projective λ give nonproportional polynomials (the displayed terms have distinct total degrees). Treat F_λ as A(a)b²+B(a)b+C(a). Call λ good if B²−4AC has degree four and four distinct roots. The bad locus is cut out by the vanishing of the leading coefficient times the discriminant, a nonzero polynomial of bounded degree: λ=(2,0,1,0,1) gives discriminant −4(a⁴−a²+2), squarefree for p>7. Thus there are p⁴+O(p³) good choices and O(p³) bad. For good λ the nonsquare discriminant gives irreducibility over the algebraic closure of F_p(a), and A,B,C have no common root (it would give a repeated discriminant zero). Hence F_λ is absolutely irreducible as a polynomial in (a,b).

Each good curve has p+O(√p) affine points: for A(a)≠0 count 1+χ(B²−4AC), apply the [squarefree quadratic character-sum estimate](https://web.math.princeton.edu/~nmk/mellin324book.pdf#page=5), and account for the at most two exceptional a's. A bad curve still has O(p) points by the elementary zero bound for a nonzero polynomial of degree ≤4.

## Incidence count without counting one defect twice

For good λ, after picking any prior pairs the next pair loses only O_m(1) choices to repeated slopes. Vertical and horizontal lines are not components of an irreducible good curve. The diagonal contributes O(1) points as well, because F_λ(a,a) has coefficients with nonzero factors 1,2,6,2,1 in successive distinct powers when p>3. Thus a good λ supplies p^m+O_m(p^(m−1/2)) admissible tuples.

The tuples whose first four coefficient rows are dependent contribute only O_m(p^(m−1)) per good λ. At each of the four choices, the previous rows span dimension at most three. Choose another hyperplane λ′≠λ containing their span. The next row can fail to increase rank only when its pair is on both curves. Since F_λ is absolutely irreducible and F_λ′ is nonproportional **of possibly lower degree**, their intersection is bounded by Bézout provided F_λ does not divide F_λ′. For good λ this is automatic: the two have bidegree bounded by (2,2), and a degree-four discriminant with no repeated root forces degree two in each coordinate by symmetry. A quotient of F_λ′ by F_λ would then be constant. At most 16 pair choices fail at any such step. A union bound proves the claim.

For the remaining tuples the first four rows have rank four, so λ is their unique hyperplane. Summing over good λ counts these tuples exactly once and gives p^(m+4)+O_m(p^(m+7/2)). For an upper bound, counting all good incidences adds at most O_m(p^(m+3)), and bad λ supply at most O_m(p^(m+3)) incidences by the elementary point bound. Finally divide by (p)_(2m)=p^(2m)(1+O_m(1/p)). The typical deficient tuple with fixed m has rank four.

As a numerical control (not a proof), 25,000 seeded samples for each m and prime gave rank failures at p=101,251,503 of 268,88,55 for m=5, and 4,1,0 for m=6. Each failure in this sample had rank four. The [fractional overlap discussion](https://github.com/eliottcassidy2000/math/commit/115de613d181ef4e53fb699f9c3c17a2d94caee1) motivates the distinction between incidence count and actual union probability; here generic uniqueness and a bounded-degree exception set replace an overlap inequality.
