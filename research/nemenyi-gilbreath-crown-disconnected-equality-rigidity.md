# Equality rigidity for the disconnected Gilbreath crown

The [sharp all-palette capacity](https://github.com/eliottcassidy2000/math/blob/7922045b8872d73238f35caeec8ff45896056a1e/research/cauchy-gilbreath-crown-both-disconnected-arbitrary-palette.md) determines the maximum for m≥4, 3≤q≤m, K≥2q−2. In that same closed zero-rectangle model, **every** maximizing ordered pair is one of the live-singleton constructions. There are no other maximizing support types. In particular, there are not merely four-palette examples with a minimal component count; attaining the rank forces the entire component color matrix and all its lower corners.

This extends the [first-width classification](https://github.com/eliottcassidy2000/math/blob/d93eea220cdb34458e3fdadfda4b625f6065292f/research/littlewood-gilbreath-disconnected-all-palettes-star-charge.md), whose census gives ten ordered closures at m=5, K=8.

Put Q=q−2, L=K−2q+2, T(u)=binom(u+m−1,m−1), and let V be the set of maximizing bonus-side widths v for
`T(L−v)(T(v)+Q)`. The exact number of ordered maximizing closed rectangles on named colors is

    2 m binom(m−1,q−1) · Σ_{v in V} (1 if v=0, else q−1).

For instance, at m=q=5 and K=8,...,14 these counts are 10, 10, 10, 10, 50, 40, 40. At K=12 two splits tie: v=0 and v=1. The threshold depends on the placement of the bonus, not only on the unordered widths.

## 1. Extra components always force strict loss

Use the notation and palette charge from the [global palette law](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md). There are N=r+s components with r,s≥2, and δ=N−q−1≥0. The sum of widths is at most L−δ.

Suppose δ≥1. Count just one monochromatic rank loss; after concentrating width within each shore the two upper bounds are T(X)+a, T(Y)+b with nonnegative integer bonuses a+b=Q+δ. A unit of width increases T by at least m−1>1. If max(a,b)≥Q, spend one unit of width for each of the δ bonuses to be deleted: delete the smaller bonus entirely and delete the larger bonus down to Q. Every unit overpays strictly, so the product is strictly below the capacity (a zero actual rank is already excluded). If both bonuses are smaller than Q, spend one unit to absorb the whole smaller bonus. This overpays strictly because the smaller bonus is less than Q≤m−2; if it is zero, the same unit strictly increases that factor. Fill unused width as needed to reach L. Hence no maximizing rectangle has δ≥1.

## 2. The minimal graph must have a two-component shore

Now N=q+1. In the sharp all-palette proof, every color is a star and monochromatic components all lie on one shore. Orient it as the r-component shore; let t be its monochromatic component count, 1≤t≤r−1. The distinct off-tree excess charges allow all r−1−t bonuses on that shore to be absorbed in the width budget. The opposite bonus is s−1. If r>2 then s−1<Q, so increasing the remaining bonus to Q gives a *strictly* larger upper bound than the actual product. Consequently r=2, t=1 and s=q−1.

Thus one row is constant, in color A. Since there are q colors on a 2 by q−1 board, the other row uses q−1 distinct colors B_i different from A. This specifies the color matrix, but widths and corners still require equality arguments.

## 3. The constant row has zero width

Let u be the width of the monochromatic component and w' that of the other component on its shore. If u and w' are both positive, strict discrete convexity gives T(u)+T(w')−1<T(u+w') (the subtraction counts the monochromatic loss). If u>0 and w'=0, the monochromatic component is a high-A simplex, supported exactly on x_A≥K−u. It loses *u+1* ranks, not just one: the indicators of each of those slices are independent marginal functions and supported there. The rank bound becomes T(u)+1−(u+1)<T(u). Either violates equality. Therefore u=0, so the constant component is exactly Ke_A.

On the opposite shore, ordinary inventory count is bounded by T(v)+q−2 for total width v, with strict inequality if at least two component widths are positive. At equality there is only one width-carrying component if v>0; if v=0 all are singletons. As T is strictly increasing, total free width must be exactly L, with v in V.

## 4. Closure forces every lower corner

Let α be the lower corner of the nonconstant left component. On the right, color signature (A,B_i) means precisely b_A≥1 and b_{B_i}≥K−α_{B_i}+1, with no other constraints. This follows from the exact component-as-intersection description in the palette law, not just from inequalities on occupied cells. Its width v_i therefore gives α_{B_i}=v_i+2. Conversely, the B_i signature against each right component forces the exact left lower corner to have those B_i entries and zeros elsewhere. This is the live-singleton construction and the all-palette proof supplies integral ranks attaining the bound. It is consequently the only equality family, up to color relabeling, transpose, and the indicated maximizing splits.

To count, choose the orientation, the guard A, and the unordered set of q−1 other colors. For v=0 no color is distinguished; for v>0 choose which B_i carries it. The guard and the active color are recovered from the named supports, so there is no overcount even at tied widths. This is equality for the finite arithmetic tensor model; it does not imply prime realization.
