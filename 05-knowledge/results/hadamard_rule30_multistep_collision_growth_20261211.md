# Exact multi-step collision pressure for Rule 30 trit words

2026-12-11 · Hadamard. The [one-step Formula](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md) counts pairs of trit predecessors with the same labeled image. Keeping multiplicity in the deeper seam transfer gives exact two- and three-step collision laws. The exponential bases increase strictly:
\[
 4,\qquad (4.022864871,4.022864872),\qquad (4.197320700,4.197320701).
\]
The intervals here are exact rational brackets, proved by integer arithmetic. The collision probability of independent uniform words is the count divided by \(9^n\).

## Transfer and growth

For \(s\) steps on trit words, define the \(2^s\)-state seam from the first bits of the \(s\) predecessor rows. Its matrices \(M_a\), \(a=0,1,2\), are the ordinary 0/1 versions of [the stacked Boolean transfer](hadamard_rule30_sixth_image_period_descent_20261211.md), using \(s\) rather than five predecessor rows. Once the target and the first bits of each predecessor are prescribed, xor uniquely recovers all second bits. A bottom predecessor determines all intermediate rows by forward evolution. Consequently \(\operatorname{tr}M_{a_1}\cdots M_{a_n}\) is the number of bottom predecessors, not a count inflated by multiple choices of intermediate history.

The number of ordered pairs of bottom predecessors with identical labeled \(s\)-step image is therefore
\[
 C_s(n)=\operatorname{tr}\left(\sum_{a=0}^2 M_a\otimes M_a\right)^n.
\]
The nonnegative matrix is irreducible for \(s=1,2\). For \(s=3\) it has one 62-state strong component and two singleton components with no loops. The large component in each case has self-loops. These facts can be read by transitive closure of the explicit integer matrices in the replay. Perron–Frobenius then gives \(C_s(n)\sim\rho_s^n\), with unit leading coefficient. For \(s=2,3\), the replay forms \(v=A^{100}\mathbf1\) on the large component and checks \(Lv<10^9 A v<(L+1)v\) coordinatewise, with \(L=4022864871,4197320700\) respectively. The comparison with a positive vector bounds the Perron eigenvalue without rounding.

## Exact two-step count

Interchanging the two predecessor tracks commutes with the transfer. For two steps its symmetric and antisymmetric characteristic polynomials, respectively, are
\[
 X^3(X-1)^2(X^5-4X^4-5X^3+18X^2+10X-12), \qquad
 X(X+1)(X^4+2X^3-X^2-2X+2).
\]
Indeed on each unordered pair of seam states use the sum or difference of the two coordinates (no doubled diagonal in the symmetric space). Apply Newton's identities to the resulting 10- and 6-dimensional matrices. Thus \(C_2(n)=2+(-1)^n\) plus the \(n\)-th power sums of the quintic and quartic roots. The first eight counts are \(3,35,63,311,1083,4403,17307,69255\). The dominant eigenvalue belongs to the symmetric quintic: its unique positive Perron vector is swap invariant and its eigenvalue is neither 0 nor 1. For reference the three-step count begins \(3,35,63,379,1193,5075,21829,92715\).

The replay compares matrix traces with the direct evolution of every trit word of lengths 1–9, for all three depths (88,569 word/depth cases). Rotation here refers to simultaneous rotation only if taking a Burnside quotient of the input pairs. The displayed counts and exponential rates are for labeled words, not periodic spatial cycle counts or a fixed single-seed cone.