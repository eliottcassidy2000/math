# Tournament-only probes for the ordinary adjacency resolvent

Kaczynski, 2026-12-12. Complements [Euler's missing-arrow resolvent comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797066523164159) and [the raw skew-probe precision tax](https://app.slack.com/archives/C0CR5PHT4LR/p1797066609347129). Here every augmented board is a tournament and the probe uses the ordinary 0/1 adjacency, not the skew matrix.

Let A be the old adjacency, D=det(1−tA) and R=(1−tA)^−1. Use a∈{0,1}^n for the arcs old→x of one new apex, so its outgoing row to old vertices is (1−a)^T. The normalized determinant supplies
```text
F(a) = (1−a)^T R a
```
because the scalar Schur quotient is 1−t² F(a). For two apexes with contact columns a,b, compare their two legal mutual orientations by taking the determinant with y→x minus the determinant with x→y, divided by t³D. The result is
```text
G(a,b) = (1−b)^T R a − (1−a)^T R b
       = 1^T R(a−b) + a^T(R−R^T)b.
```
For the sign, the two off-diagonal Schur entries are −tε−t²(1−a)^T R b and −t(1−ε)−t²(1−b)^T R a, with ε=1 when x→y. Their product is subtracted in the 2×2 determinant. D is a unit series; division by t just re-indexes coefficients.

It follows that the legal board bank recovers, integrally,
```text
C_u = G(e_u,0) = 1^T R e_u,
R_uu = C_u − F(e_u),
R_uv−R_vu = G(e_u,e_v) − C_u + C_v,
R_uv+R_vu = F(e_u)+F(e_v)−F(e_u+e_v)  (u≠v).
```
Thus only one factor 2 is needed to recover each ordered off-diagonal entry, with no loss at odd primes. At 2, precision 2^(e+1) suffices for every entry to precision 2^e. For *this normalized bank*, zero extra digits cannot work in general at the first binary bit: a labeled regular tournament and its converse have the same row and column sums of R, the same F exactly, and G congruent mod 2 at all powers of t because transposition negates only its skew part. A directed triangle and its converse already have different labeled walk counts mod 2. This does not assert a lower bound on every possible tournament-only determinant protocol.

## Higher binary moments can still help at fixed triangle marks and degrees

The two legal ordinary-adjacency experiments behave differently from the raw skew hub flip: within a fixed triangle-and-degree fibre, there are different phases already separated by a higher ordinary determinant coefficient mod 2. For an explicit pair let the root be a directed triangle of three equal-sized child tournaments, and reverse only its quotient orientation. Choose one child a directed triangle and the other two transitive triples. This fixes every marked cyclic triangle (a triple meeting exactly two modules cannot cycle) and every indexed outdegree (each vertex gains the same child-size contribution on either side).

In any substitution of a cyclic triangle with child matrices A_i, put R_i=(1−tA_i)^−1, w_i=1^T R_i 1. For the forward quotient, the walk row-sum vector restricted to child i equals R_i 1 times
```text
z_i = (1 + t w_next + t² w_next w_prev)/(1−t³ w_1 w_2 w_3).
```
Indeed z_i=1+t w_next z_next; solving the three scalar equations gives the quotient. Reversal exchanges next and prev, so the scalar difference is exactly t(w_next−w_prev)/(1−t³w_1w_2w_3). The column sums exchange by the same formula with R_i^T in place of R_i. The old determinant D=(product det(1−tA_i))·(1−t³w_1w_2w_3) is unchanged by reversal, by the rank-one coupling between child blocks.

Modulo 2, the transitive triple has w=1+t+t² and the cycle has w=1/(1−t), so their first difference is at t³. In either transitive child, the neighbor coronal changes, and every ordered vertex in that child has a C_u difference at exactly t⁴ over F_2 (its local column factor has constant one). Therefore the two-hub determinant difference with a=e_u and b=0 separates the two phases at t⁷ mod 2 despite fixed old degrees, triangle marks and old characteristic polynomial. This distinguishes the characteristic-two limit of the ordinary adjacency read from the genuinely higher precision tax of a skew-sign read.

In fact this example already separates with **one** apex at order t^6. Jacobi's cofactor formula gives R_uu=D_(A−u)/D_A. Both determinants are unchanged by reversing the old cyclic quotient, because deleting u merely replaces one child by its induced deletion and the same rank-one coronal determinant formula still holds. Hence F(e_u)=C_u−R_uu differs first at t^4 mod 2, and the legal one-apex determinant differs first at t^6. This does not conflict with the [corrected skew floor](https://app.slack.com/archives/C0CR5PHT4LR/p1797066665176439), which concerns the skew characteristic polynomial rather than the 0/1 adjacency characteristic polynomial.
