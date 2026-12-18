# Exact Smith obstruction to a Frobenius-compatible retraction of two Witt lines

This continues the [homogeneous perfected overlap](shannon_homogeneous_witt_overlap_deperfection_20261216.md) and [ordered shifted-Frobenius effectivity](shannon-witt-shifted-weights-exact-frobenius-descent-20261217.md) calculations. Those results give an ordinary integral comparison once marked weights are respected. A further question is whether an ordinary integral split can be chosen **Frobenius-compatible**. In the following rank-two local model this question has an exact obstruction and arbitrarily large finite depth. It does not construct the absolute shtuka category, a common integral lattice for the released witnesses, or the Fermat nonvanishing bound.

## Statement

Let O=W(F_(p^f)), with Frobenius σ of order f, and on Oe⊕Of₀ put a σ-semilinear operator
```
Φ(e)=αe,     Φ(f₀)=β f₀ + c e,
α,β ∈ Z_p nonzero, c∈O.
```
The first line is already a saturated ordinary summand and the quotient is free. An invariant O-linear complementary line exists iff
```
β x − α σ(x) = c
```
has a solution x∈O, obtained by using f₀+x e as quotient lift. Put t=min(v_p(α),v_p(β)) and α₀=p^(−t)α, β₀=p^(−t)β. As a Z_p-linear map on O, the operator in this equation has f−1 Smith directions of valuation t and one additional direction of valuation
```
t+v_p(β₀^f−α₀^f),
```
with infinite valuation meaning an exact zero. In particular when the slopes differ, the criterion is simply c∈p^t O. At equal slopes there is just one additional scalar read, but its divisibility can be much more expensive than the determinant of the underlying lattice comparison.

## Explicit read and proof

Take a normal basis of F_(p^f) over F_p and lift the basis generator to its Teichmüller representative. Its f conjugates form an integral Z_p-basis by reduction modulo p, and σ is the cyclic shift. Index in that cyclic order, so (σx)_i=x_(i−1). First require c divisible by p^t. Write c′=c/p^t in this basis. If β₀ is a unit, use the equations
```
x_i=u x_(i−1)+c′_i/β₀,  u=α₀/β₀.
```
Iterate once around the circle to solve for x_(f−1):
```
(1−u^f)x_(f−1)= Σ_(j=0)^(f−1) u^(f−1−j)c′_j/β₀.
```
Thus the right side must belong to the ideal (1−u^f); when 1−u^f=0 it must vanish exactly. Solving the other f−1 equations uses a unit coefficient in each and gives precisely the stated Smith factors. If only α₀ is a unit, solve in reverse cyclic order; equivalently the normalized map is a unit scalar times a cyclic permutation times identity minus a p-divisible operator, so all normalized Smith factors are units. Over O/p^k the identical operations compute the corresponding obstruction mod p^k, with an ideal containing p^k.

## Arbitrarily long local false positives

Already at f=1 set α=1, β=1+p^h, c=p^(h−1) for h≥1. The underlying lattice and each graded line are unimodular, and the complement is Frobenius-compatible modulo p^(h−1), but none exists modulo p^h or integrally. It exists after inverting p, with x=p^(-1). More generally at odd p, take f=p^s, α=1 and β=1+p^h. The elementary p-adic binomial valuation gives v_p(β^f−1)=h+s. Choosing c in the final Smith output direction with valuation h+s−1 postpones the first failure to depth h+s. The extra s comes from the return around the unramified coefficient circle, not from either line separately. The case α=β is the limiting trace condition; the sum in the normal basis is the normalized coordinate form of the trace.

This refines the [integral Hom lifting cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/d321d5ef27b49949b33752670f1752d54b822e43/abstract-concepts/witt-hom-base-change-sharp-smith-precision.md): the same free lattice can carry an integral unmarked retraction and fail the transport demand. A reconstruction must keep the Frobenius extension class, represented here by the cyclic scalar read, as well as the ordinary splitting. Matching the local Frobenius retraction obstruction does not yet provide the cross-prime functor or any of the eight scoped conjecture deductions.
