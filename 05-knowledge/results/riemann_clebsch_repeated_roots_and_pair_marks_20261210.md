# Collision boundaries on the zero-cube Clebsch slice

Let a Pollock quintet be a centered rational or integral list of five
entries, and use `M=Σ x_i²` for the square moment. Work on the
slice `Σ x_i³=0`. The following separate three boundary phenomena.

1. Every rational quintet on this slice with a repeated entry is
   of the opposite-pair form `(0,a,−a,b,−b)`. In particular every
   quintet off the rational Clebsch lines has five distinct,
   nonzero entries and no opposite pair.
2. An off-line quintet may nevertheless have a repeated pair sum.
   This happens precisely on the following marked conic, with
   `s≠0` and `A,B≠±s`:
   ```
   ( (s+A)/2, (s−A)/2, (s+B)/2, (s−B)/2, −2s ),
   A²+B²=10s²,   M=10s².
   ```
   In the integer box of height R there are Θ(R log R) such
   sorted quintets, and Θ(R) individually primitive ones.
3. All off-diagonal equal-square collisions with at least one
   off-line quintet and either a common entry or a common pair
   sum contribute only `O_ε(R^(4/3+ε))`. In particular the
   marked off-line contribution lies below even the `R²`
   second term of the known line/line asymptotic.

## 1. A rational transposition section has rank zero

For a repeated entry a=0, the other three entries have zero sum
and zero cube sum, so their product is zero and the list is on
the lines. For a≠0 write the list as `(a,a,b,c,d)). Centering
and the cubic equation give
`(b+2a)(c+2a)(d+2a)=2a³`. Thus the three rational
numbers u,v,w obtained by shifting b,c,d by 2a and dividing by a
satisfy
```
u+v+w=4,     uvw=2.
```
Taking `X=1−2/u`, `Y=(v−w)/u` produces
`E: Y²=X³+X²−X`: this follows directly by substituting
`(v−w)²=(4−u)²−8/u`. Conversely, any point with X≠1
recovers the ordered triple by recovering its sum and difference.

For completeness, the rational points required here follow from
the standard [two-isogeny descent formula, §X.4](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf).
For `y²=x³+a x²+b x` the squareclass map sends an ordinary point
to x, (0,0) to b, and infinity to 1. Its image is supported on
signed squarefree divisors of b. The companion has coefficients
`(−2a,a²−4b)`. The product of the two image sizes is
`2^(rank+2)`. Here b=−1, so the first image is {1,−1}.
The companion is `Y²=X(X²−2X+5)`; the quadratic factor is
positive everywhere, so any nonzero x is positive. Its image is
exactly {1,5}, as seen from infinity and its 2-torsion point.
Thus E has rank zero. Its discriminant is 80, and the point
counts mod 3 and 7 are both 6. Prime-to-p torsion injection at
these two primes implies that rational torsion has size at most
6. The six points are infinity, (0,0), and (±1,±1) with
independent signs. The finite points with X≠1 give only
the ordered permutations of (1,1,2). Undoing the shift proves
the opposite-pair description. Independently, any occurrence
of zero or an opposite pair in a centered cube-zero list
forces the opposite-pair form by the same cubic identity for
three centered entries.

## 2. Two equal pair sums inside one quintet

Off the lines there are no repeated entries, so two distinct
pairs of the same sum s cannot share a slot. With gaps A and
B their four entries take the displayed form. The fifth entry
is −2s; hence s=0 would be on the lines. Their cube sum is
`(3s/4)(A²+B²−10s²)`, and their square sum is
`5s²+(A²+B²)/2`. A zero entry occurs on this conic exactly
when A or B is ±s, which removes just finitely many rays.
For example, (s,A,B)=(5,−9,13) gives the primitive off-line
quintet (−10,−4,−2,7,9) with square moment 250.

For the count, take s>0 up to a possible overall sign.
Every rational point of `a²+b²=10` is the rotation of 1+3i
by a rational unit complex number, parametrized by
`(u+iv)²/(u²+v²)` for coprime integers u,v, with the real
parameter infinity allowed. This gives triples
```
A=u²−v²−6uv,  B=3(u²−v²)+2uv,  S=u²+v².
```
Their common divisor is at most 20: it divides S and
`3A−B=−20uv`, and `gcd(S,uv)=1`. Reducing to a
primitive triple and, if needed, multiplying by 2 to make the
half entries integral yields the primitive quintet on its ray.
Indeed a common divisor of the five entries must divide the
pair sum and both gaps; the only potential extra factor from
doubling the triple is 2, and that would make the undoubled
entries integral. The height therefore stays comparable to
`u²+v²`, with absolute constants. The map is bounded-to-one
on reduced rational parameters: a quintet has at most finitely
many marks, uniformly (ten pairs), and each marked conic point
has a unique projective parameter.

This bounds the number of primitive quintets by O(R).
For the matching lower count one can restrict to coprime u,v
of opposite parity with `T≤u≤2T` and `1≤v≤T`, away
from the finitely many removed slopes. There are Θ(T²) such
pairs by Möbius inversion in the rectangle: their density is
`(1/2)∏_(p odd)(1−p^(−2))` and the error is
`O(T log T)`. Their heights are comparable to T².
Every primitive ray has exactly floor(R/height) positive
integer scalings in the box. Summing the preceding upper bound
and using well-separated geometric shells for the lower bound
gives Θ(R log R). This is a count of lists with an internal
mark, not of collisions.

## 3. Marked collisions with an off-line member are negligible

There are `O_ε(R^(4/3+ε))` off-line choices by the
[Clebsch reduction and Heath-Brown bound](pollock_zero_cube_clebsch_rational_lines_20261210.md).
For each such list there are just five possible shared entries.
For any one, [the fixed-entry factorization](weil_pollock_fixed_cube_moment_shells_20261210.md)
gives `O_ε(R^ε)` partners, including the zero-product
exception at fixed square moment.

There are likewise at most ten candidate shared pair sums s,
all nonzero because the first list is off-line. If M is fixed
and x,y,z complement a pair of sum s, Newton's identities
give
```
(x+2s)(y+2s)(z+2s) = s(5s²−M/2).
```
If this product is nonzero, signed ordered factorization gives
`O_ε(R^ε)` possible triples. The pair has its sum and square
sum fixed by the triple, so there is at most one unordered
pair for each triple. If the product is zero, both lists
contain −2s and the fixed-entry argument applies. This proves
the marked collision bound after adjusting ε.

In particular neither a repeated root, a shared root, nor a
shared pair sum is needed to state the remaining off-line
problem: **two internally distinct, disjoint quintets with
disjoint pair-sum sets** are the only off-line sector still
capable of affecting either of the first two terms asymptotically.
The proof does not bound that sector by `o(R²)`.
