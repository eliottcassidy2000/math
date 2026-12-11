# A perspective metric for p-option tournaments: creation, deletion and the integral defect

2026-12-11. Extends the [rooted perspective count and guarded children](micro_macro_descent_atlas_20261205/A-DISTINCT-CHILD-FOR-EVERY-TOURNAMENT-PERSPECTIVE.md), the [perspective ladder](https://github.com/eliottcassidy2000/math/commit/b02d6b5a1963f071d51bcebc0f643ca2f137808b), and the [marked phase comparison](https://github.com/eliottcassidy2000/math/commit/f327ecb1f7d2d5fcb6b1679962f89228db1b2786). This is an exact discrete comparison model, not a definition of an absolute shtuka.

Let C be a palette of size p with an involution *, and let f be its number of fixed colors. Color ordered pairs with the rule c(v,u)=c(u,v)*. Ordinary tournaments have (p,f)=(2,0); additive skew colors in F_p for odd p have f=1 and retain a literal symmetric zero. Denote the number of unrooted classes of order n by a_n and the number of marked-vertex classes (vertex perspectives) by b_n.

## What the early equalities counted

For a vertex permutation of cycle type λ with lengths l_i let
```
g(λ)=sum_i floor((l_i−1)/2) + sum_(i<j) gcd(l_i,l_j),
h(λ)=# even l_i,   z_λ=product_j j^(m_j) m_j!.
```
Then exactly
```
a_n = sum_(λ⊢n) p^g(λ) f^h(λ)/z_λ,
b_n = sum_(λ⊢n) m_1(λ) p^g(λ) f^h(λ)/z_λ,
```
with 0^0=1. Between vertex cycles the edge orbits are gcd orbits with no orientation reversal. Inside one cycle, each unoriented distance below the half-way point gives a free choice; at the even antipode the color must be fixed by *. Counting the marked vertex in Burnside supplies m_1. In particular:
```
p,f   n=2        n=3        n=4         n=5            n=6
2,0   (1,2)      (2,4)      (4,12)      (12,48)        (56,296)
3,1   (2,3)      (7,15)     (42,138)    (582,2682)     (21480,125172)
5,1   (3,5)      (25,65)    (695,2675)  (82880,411100) (42598925,255150025)
```
Entries are (a_n,b_n). The original coincidence b_n=a_(n+1) lasts through n=3 and n=4 but b_5=48≠56. The exact cross-order bridge is b_(n+1)=sum_[T at n] |C^n/Aut(T)|, because removing the root leaves its incident-colored star. Marked deletion and unmarked grouping are different operations.

## A metric where the ladder is exact

Let V_n be the free module on unrooted order-n classes. Define U_n by appending an extra vertex in all p^n possible stars, each with coefficient one before projection to classes. Define D_n by deleting each of the n vertices, also with multiplicity. Then
```
D_(n+1) U_n = p U_(n−1) D_n + p^n I.
```
Deleting the new vertex gives p^n copies of the original structure. Deleting an old vertex leaves its star to the new vertex unobserved; that pair has exactly p completions. This is the only extra factor. In the rational ladder put R_n=p^(−n) U_n. Then D R−R D=I, without any choice of representatives.

Declare the class basis orthogonal with squared norm p^binom(n,2)|Aut(T)|. Then D and R are adjoint for this metric. Indeed u_XY |Aut(Y)| = d_YX |Aut(X)|, where u_XY and d_YX are the raw up and down coefficients: both sides count a choice of appended star and a label-preserving isomorphism to Y, or equivalently a chosen deleted vertex of Y and an isomorphism of what remains to X. The palette-power metric ratio makes the normalized up map adjoint.

Write P_j=ker D_j with a_(−1)=0. Since D R=I+R D is positive definite, R is injective and D surjective. Orthogonal decomposition, then induction, gives
```
V_n = ⊕_(0≤j≤n) R^(n−j) P_j,       dim P_j=a_j−a_(j−1),
D_(n+1) R_n on R^(n−j)P_j has eigenvalue n+1−j.
```
This follows by commuting D through powers of R and using D P_j=0. Thus the metric canonically separates inherited directions and primitive new channels. It does not predict the next class count from a single lower scalar: its genuinely new summand is P_(n+1). Trace, determinant and ordinary Burnside counts measure different things.

## The discrepancy is integral, not a phase-label error

On the original integer class lattice the return D_(n+1)U_n is integral and injective, with
```
|coker(D U)| = p^(n a_n) product_(j=0)^n (n+1−j)^(a_j−a_(j−1)).
```
This is just the index of an injective integer endomorphism from its exact eigenvalues. In particular at a prime dividing p the normalization is not integral; for n≥1 the raw return even vanishes mod that prime, while the rational normalized return has positive spectrum. The marked lattice therefore remembers a concrete comparison cost that the rational metric erases. Away from primes dividing p or (n+1)!, spectral projectors also split integrally, since eigenvalue differences are units. No Frobenius-compatible global geometry is implied by this toy lattice.
