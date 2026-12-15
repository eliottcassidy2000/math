# Nonsplit Gilbreath five-block counts reduce to elliptic traces

The [projective norm-cut design](https://github.com/eliottcassidy2000/math/blob/0d021c35a306748a461727843a6213b5330ff590/research/gilbreath-nonsplit-norm-torus-legendre-incidence-design.md) gives exact short-window counts, not just incidences without a specified ordering. The first genus-two term appears at five complete blocks. For an arithmetic progression of length five, its Jacobian splits over the quadratic extension, so the count still needs only elliptic traces.

Let q>5 be prime. Let N_J count nonsplit seed/start pairs with J specified consecutive complete blocks clean. Equivalently count (a,b) with a a nonsquare and b arbitrary for which chi((u−b)^2−a)=−1 for u=0,...,J−1. This equivalence uses the invertible change of block coordinates from the [one-defect reduction](https://github.com/eliottcassidy2000/each-problem/commit/4c240f92732a66b4be6eb1597fcac00abcad22eb); multiplying a by a nonzero square preserves its nonsplit type.

Write D_t=a_q(E_t)^2 for the Legendre curve E_t, and T=a_(q²)(C) for the genus-two curve C: y²=u(u−1)(u−2)(u−3)(u−4). Then

    N_1 = (q²−1)/4
    N_2 = (q²−1)/8
    N_3 = (q²−2q−3+D_2)/16
    N_4 = (q²−6q−7−D_(4/3)+2D_2+2D_3)/32
    N_5 = (q²−10q−15+4D_2+2D_3−D_(9/8)+T)/64.

These counts refer to complete blocks and a common seed. They do not locate a longest interval.

## Projective inclusion and the cross-ratio ledger

Let I(S) count all projective design sides containing S, including both sides of a norm cut. Exactly one side of every cut contains infinity. Thus N_J = I({0,...,J−1})−I({infinity,0,...,J−1}).

For a set S of size r, sum over off-base z the indicator that its r signs are all equal. Its expansion is 2^(1−r) times the sum of sign products over every even subset U of S. Dividing by two identifies z and its conjugate. For U nonempty, move one member of U to infinity: the common sign disappears because |U| is even. The remaining character product is for the double cover branched at U, with odd-degree affine equation. Its off-base sum is −a_(q²)(C_U)−q+|U|−1, subtracting the nonzero base values from the full character sum. Empty U contributes q(q−1). In particular

    32 I(S), if |S|=5: q²−6q+25−sum_(|U|=4) D_U
    64 I(S), if |S|=6: q²−2q+65−sum_(|U|=4) D_U−a_(q²)(C_S).

On the five finite points 0,1,2,3,4, the four-point terms have cross-ratios 4/3 (twice), 3 (twice), and 9/8 (once), up to the six usual cross-ratio changes. Including infinity adds 2 (four times), 3 (four times), and 4/3 (twice). The squared Legendre trace is invariant under these changes because they preserve the branch set up to a projective map and quadratic twisting. Inserting the ledger into the difference gives the displayed formula for N_5; the four-point design formula similarly gives N_3 and N_4.

## An elliptic quotient for the five-term progression

Write v=u−2, so C is y²=v(v²−1)(v²−4). Choose w with w²=2 in F_(q²). The involution

    (v,y) -> (2/v, 2w y/v³)

and its product with the hyperelliptic involution give two degree-two quotients. Set s=v+2/v and r_±=y(v±w)/v². The two quotient equations are

    E_±: r²=(s²−9)(s±2w).

The maps yield a genus-two isogeny to E_+ times E_-: the two pulled-back regular differential lines are invariant and anti-invariant under the displayed involution and are independent because the characteristic is odd. Over F_(q²), negating s makes the equations equal up to a square factor −1. Hence T=2 a_(q²)(E_+). When w is already in F_q this further equals 2(a_q(E_+)²−2q). This links a five-block count back to elliptic curves, not to a new assumption on prime gaps.

Direct enumeration verified the quotient and the formula against the quadratic-extension count through q=101. At q=4001, where sqrt(2) is in the base field, the five block count is 250,256 and T=−14,204; a direct scan of the seed/start pairs also gives 250,256. The atlas's [Paley norm-cut entry](https://github.com/eliottcassidy2000/abstract-structures/blob/92898c3d0a05960a0f08e36ccfd0bffc9ed27be0/abstract-concepts/paley-norm-cuts-legendre-four-point-incidence.md) explains the distinction between these marked progression counts and the longest progression witness. All results remain in the finite one-defect residue model.
