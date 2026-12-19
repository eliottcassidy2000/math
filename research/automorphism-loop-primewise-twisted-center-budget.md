# An exact center-size budget for primewise twisted kernel loops

In the [primewise split recurrence](https://github.com/eliottcassidy2000/math/blob/a82ca0b12368ee0fb0f3a76283d4f2d4c1635caa/research/euler-twisted-automorphism-loop-primewise-reduction.md), fix one prime, write D=(L_ab)_p, and suppose a nonconstant periodic sequence satisfies
```
P_(i+1) ≅ Hom(D,Z(P_i)) ⋊ Aut(P_i).
```
If |D|=p^d with d≥1, then **some center has exponent strictly greater than p^d** (greater than the order of the entire shear source, not just greater than its exponent). In particular for D=(C_p)^d this rules out a nonconstant twisted loop all of whose centers have exponent at most p^d. This is necessary, not sufficient, and does not cover non-split phases.

## Exact invariant

Let d_j count cyclic factors of D of order at least p^j, and let z_(i,j) count cyclic factors of Z(P_i) of order at least p^j. Set b=max{j:d_j>0}; then d=∑ d_j. Write o_i=log_p |Out(P_i)|, well defined because the next twisted phase is a p-group and projects onto Aut(P_i). The order quotient is
```
log_p (|P_(i+1)|/|P_i|)
   = o_i + ∑_j (d_j−1) z_(i,j).
```
Indeed the homomorphism factor has log order ∑_j d_j z_(i,j), and the inner subgroup has order |P_i|/|Z(P_i)|. Summing over the cycle gives the exact budget
```
∑_(i,j>b) z_(i,j) = ∑_i o_i + ∑_(i,1≤j≤b) (d_j−1) z_(i,j).
```
Thus a loop needs center layers beyond the shear exponent to pay for both all outer automorphisms and the excess visits at shear ranks greater than one.

## Bound by the full source order

At least one o_i>0 in a nonconstant cycle: for a nonabelian p-group use [Gaschütz's noninner automorphism theorem](https://www.sciencedirect.com/science/article/pii/0021869366900457/pdf#page=1), while an abelian p-group has some nonidentity automorphism unless it is trivial or C₂. A nonconstant cycle cannot consist only of those latter two, since the trivial group has trivial successor. Consequently there must be some center layer above b. Put B=max_i log_p exp Z(P_i), and T=∑_i z_(i,b)>0. Each z_(i,j) decreases with j. The left side of the budget is at most (B−b)T, while the right side is at least
```
∑_i o_i +(d−b)T.
```
Hence B>d, with the more quantitative inequality B≥d+ceil((∑_i o_i)/T).

Equivalently, in any single phase whose center exponent is at most |D|, each cyclic center factor of order p^a receives at least p^a homomorphisms from D, since ∑_j min(a,d'_j)≥min(a,∑_j d'_j)=a when d'_j are the source exponents. Such a step can never lose order, and it gains order if its outer group is nontrivial. The exact budget shows what a contracting phase must retain to offset these gains.

For D trivial the same identity simply says that the sum of center log orders equals the sum of outer log orders. No existence result or Collatz correspondence follows.
