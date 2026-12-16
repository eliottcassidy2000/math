# Exact jet loss after a common Möbius motion of all marks

The [Hasse first-error calculation](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/research/hermite-near-teichmuller-all-short-jets-and-structured-errors.md) distinguishes correlated errors from a single displaced mark. Here is a nonlinear family with an exact all-depth answer: move the whole Teichmüller bank by one integral fractional linear transformation before applying the common collision factor.

Let q=p^f, R be unramified with residue F_q, and B_i be the named Teichmüller lifts. Take F(X)=(aX+b)/(cX+d), with a,d integral units, b integral, and v_p(c)=h≥1 (h=∞ when c=0). The new marks are δF(B_i), where v_p(δ)=k≥1. For 2≤r≤p, let e=v_p(r), L=r−1. Then the largest Smith loss of the length-r Hermite bank is exactly
`r(q−1)k + max(0, Lk−f, L(k−h)−e).`
For c=0 omit the last term. In particular the structured bank retains the ideal cutoff iff Lh+e≥min(f,Lk). This is an absolute precision statement, not a formula for every higher change relative to the exact Teichmüller coefficients.

## Transform the inverse germ before truncating

As in the [inverse-jet formula](https://github.com/eliottcassidy2000/math/blob/cd706571cd7dfdcbf71dd147253a3901ada04474/research/hermite-full-teichmuller-cluster-sharp-largest-smith.md), let W_i(B;t)=∏_{j≠i}(1+t/(B_i−B_j))^(−r), and put λ_i=(ad−bc)/(cB_i+d)², η_i=c/(cB_i+d). The local motion is F(B_i+t)−F(B_i)=λ_i t/(1+η_i t), and all pair separations on the normalized bank remain units. Direct subtraction gives
`1+(F(B_i+t)−F(B_i))/(F(B_i)−F(B_j)) = (1+t/(B_i−B_j))/(1+η_i t).`
Inverting the local motion gives the exact formal series identity
`W_i(F(B);T)=(1−η_i T/λ_i)^(-r(q−1)) · W_i(B;T/(λ_i−η_i T)).`
This is a coordinate comparison at the actual named marks, with the same λ and η in the two factors.

For 1≤l≤L, the coefficient contributed by the constant term of W_i(B) is binom(r(q−1)+l−1,l)(η_i/λ_i)^l; it has valuation e+lh. Indeed l! is a unit and the numerator consists of r(q−1) followed by l−1 consecutive integers, all subsequent factors units because l<r≤p. The other contributions have valuation ≥f by the ideal short-jet bound; in degree L at precision f they are just λ_i^(−L) times the old degree-L coefficient, because η_i vanishes modulo p.

At a nonzero label the old top coefficient has valuation exactly f. Its leading residue is a fixed nonzero scalar times i^(−L), because translating the mark i to mark 1 by multiplication by B_i permutes the Teichmüller bank. The reduction of λ_i is constant and that of η_i/p^h is constant and nonzero when h is finite. Therefore if f=e+Lh there cannot be cancellation at *every* nonzero label: i^(−L) is nonconstant unless L=q−1. The latter forces r=p=q and f=1, so equality with e+Lh is impossible. When the two valuations differ the smaller already wins. Thus the minimum top coefficient valuation is exactly min(f,e+Lh). The case c=0 is the ideal affine transport. The per-degree lower bounds and the exact top together give the displayed maximum after scaling T by δ: both lk−f and l(k−h)−e attain their positive maximum at L. The constant term accounts for zero in the maximum.

## Check and limits

Checked normalized top coefficients by exact arithmetic modulo 3⁷ in unramified degree 2,3,4, using F(X)=X/(1+3^h X), r=3 and h=1,2. The minimum top valuations were respectively (2,2), (3,3), (3,4), as predicted. For q=27 and h=1 the bank keeps all three ideal top digits. For q=81, the *same quadratic first error* preserves cancellation only to depth three; at collision depth k≥2 it can lose one digit versus the ideal top. A first-order Hasse vanishing is not an all-depth guarantee.

The calculation uses exact rational motion and fixed named jet coordinates. It is not the full Smith list, an identification of a Lean Witt packet, a relation between global moduli spaces, or a height bound.
