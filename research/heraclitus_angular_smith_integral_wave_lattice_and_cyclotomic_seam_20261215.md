# What the balanced angular Smith tree split loses over Z_p

[Euler’s three-band angular Smith law](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) calculates the determinant on a rational fiber-wave decomposition. Here is the exact integral cost of that decomposition and an integral model retaining the omitted data. This covers the balanced group (Z/p^b)^2, odd p and angular character ω^j, 1≤j≤p−2.

## The split lattice is not the mark lattice

Write P_t=P¹(Z/p^t), q_t=|P_t|=(p+1)p^(t−1), and Λ_d=Z_p^(P_d). Let L_1=Λ_1; for t≥2 let L_t be the functions on P_t with sum zero on each p-child fiber. Let W_d be the sum in Λ_d of the pullbacks of L_t, t≤d. These are exactly the integral vectors in each rational wave separately, and the sum is direct; W_d need not be saturated.

On each fiber use the first p−1 entries and the total as unimodular coordinates. A zero-sum wave spans the first p−1 coordinates freely; constants have total p times their value. Clearing the first coordinates shows that the inclusion W_d→Λ_d is integrally equivalent to the identity on q_d−q_(d−1) coordinates and **p times** W_(d−1)→Λ_(d−1) on the others. Consequently the exact elementary divisors of this inclusion are

    p^(d−1) repeated p+1 times;
    p^(d−t) repeated (p−1)q_(t−1) times for 2≤t≤d.

In particular Λ_d/W_d has exponent p^(d−1), and its log_p index is Σ_(t=1)^(d−1) q_t. Across all orders d≤b the omitted index exponent is Σ_(t=1)^(b−1) (b−t)q_t. This quantifies the cost of a basis respecting each rational tree wave, rather than treating averaging as a unimodular change.

## Keeping all marks: the local cyclotomic congruence

At a p-child fiber let s_x be the totals in its child branches and put

    s = Σ_x s_x,        y = Σ_x s_x ζ_p^x,        π = ζ_p−1.

The pair map Z_p^p → Z_p ⊕ Z_p[ζ_p] has image exactly the pairs with y≡s mod π. Indeed every y has a polynomial representative of degree at most p−2, whose coefficient sum agrees with y mod π, and adding a multiple of 1+X+…+X^(p−1) changes just that sum by p. The lift is unique in degree ≤p−1. More explicitly,

    s_x = (s + Tr_{Q_p(ζ_p)/Q_p}(y ζ_p^(−x)))/p.

Recursive use of this rule, starting with totals on P_1 and a cyclotomic y for each deeper parent, represents every integral mark vector uniquely. It requires one compatibility residue at each parent, not independent integer wave coordinates. For an input order e, its level-t cyclotomic value goes to output order d=b+t−e. In the sum-zero target lattice identified by evaluation divided by π, the corresponding scalar is p^(d−1)G/π, where G is the fiber Gauss sum, up to the projective chart’s sign unit. Indeed the block first aggregates all input children above level t, and the resulting convolution kills constants. At t=1 the corresponding operation is p^(b−e)F_1 on the root totals. Thus the rationally diagonal maps can be used with an exact integral boundary rule; ignoring the rule is precisely the non-unimodular change.

## The angular map actually lands in the split lattice

More intrinsically, for the full angular X and Λ=⊕_d Λ_d, W=⊕_d W_d, one has XΛ⊂W. Each source order e to target order d block is p^(d−1) times a pullback of F_t acting on **integral** fiber sums at t=d+e−b; if t≥2 its output has zero sum separately on every parent fiber. The elementary t=1 output belongs to L_1. As X is injective and preserves W, one gets

    0 → W/XΛ → Λ/XΛ → Λ/W → 0,
    XΛ/XW ≅ Λ/W.

So the same easily computed lost lattice controls both sides of the comparison. This does not claim these extensions split.

On W itself the angular map has only **two** Smith bands, b−1 and b. To see this, identify each integral zero-sum fiber with the augmentation ideal of Z_p[C_p]. Evaluation at ζ_p identifies this ideal with πZ_p[ζ_p]. The fiber convolution is then multiplication by its Gauss sum. Its π-valuation is p−1−j as in the source calculation, so multiplication has j unit Smith factors and p−1−j factors equal to p on that fiber (its ideal contains p times the lattice, and the residual index is p^(p−1−j)). Every wave sees the additional factor p^(b−1) from its opposite-order match. The elementary wave has j+1 units and p−j factors equal to p; use the base case of the source theorem. With L=Σ_(t=1)^(b−1)(b−t)q_t, the multiplicities for X|_W are

    at b−1: b(j+1) + jL;
    at b:   b(p−j) + (p−1−j)L.

For p=3,b=2,j=1, the split lattice has multiplicities (0,8,8,0), while the real mark lattice has (2,6,6,2). The difference is not an error in the determinant: the two end bands arise when we restore the integral lattice linking the waves.

[Replay](heraclitus_angular_smith_integral_wave_lattice_and_cyclotomic_seam_20261215.js) independently constructs literal angular columns, checks that each lies in W and verifies the two-band Smith profile in seven small exact instances. The cyclotomic boundary rule is an explicit scalar analogue of keeping inter-level marks in a tournament tiling staircase. It is not yet a Smith basis in the full mark lattice and not a projective Lean transfer.
