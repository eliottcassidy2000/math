# One 55-cycle of slot comparisons detects a permutation up to scale

**PROVED.** In the [finite-field lifting theorem](VORTEX.md) it suffices to test **110** differences in one direction of each unknown table and take a support union. This cuts 4,244,240 directed comparisons to 151,580. No reverse comparison, input-to-output labels or 55 by 55 determinant is required.

## The degree-two and degree-57 coordinates

The [half-grid construction](../../../research/half-natural-pythagorean-wedge-dyadic-exchange-gluing.md) sends integer registers to $u=(x+y)/2$, $v=(x-y)/2$. Both coordinates are integral or both are strict halves. Interchanging the registers changes the sign of $v$. The triple $(u^2-v^2,2uv,u^2+v^2)$ for $(x,y)=(5,3)$ is $(15,8,17)$. Here the odd registers give opposite-parity parameters $u=4,v=1$. Halving both parameters gives the same projective triple, with one integral parameter and one strict half. This last pair no longer comes from two integer registers. The shared parity matters.

For the pentagon, the conjugate roots of the adjacency equation on contrasts differ by $\sqrt5$. The corresponding identity is $3^2-5=2^2$. For degree 57 it is $17^2-15^2=8^2$. These identities produce the two determinant-one matrices in [the vortex lift](VORTEX.md).

There is also a short rational lift of the Fibonacci coordinate. For $X^2+X=56I$ on leaf contrasts put
$$
 Y_*=(17X+16I)/15 .
$$
Then $Y_*^2-Y_*=72I$ exactly. The eigenvalues $7,-8$ become $9,-8$, and $9\cdot8=72$. At 71 this becomes the Fibonacci equation with $Y_*=(I-32(2X+I))/2$ in the field. On the free space, when defined over this field, $Y_*=17Q-8I$. Since $9^{35}=1$ and $(-8)^{35}=-1$ in the field,
$$
 Y_*^{35}=2Q-I,\qquad \mathcal B|_Z=-2Y_*^{35}
$$
with $\mathcal B$ the return divided by 71 in [the plane calculation](VORTEX.md#what-the-first-return-measures). This formula requires a legitimate splitting at 71. The next test uses the full contrast matrix and avoids that restriction.

## A wheel on 56 input slots

Choose one direction of an unordered pair of exterior branches and let $T$ be the corresponding block of $\mathcal B$, equal to $66X_{ij}$ over $\mathbb F_{71}$. Choose one input slot 0 and arrange the other 55 cyclically in **any** order. Set $w_i=T(e_i-e_0)$ for $1\le i\le55$, with cyclic subscripts. Require

* each $w_i$ and each $w_i-w_{i+1}$ has exactly two nonzero coordinates,
* the union of the supports of the $w_i$ is all 56 output slots.

**Proof.** Interpret the supports as edges. Consecutive ones meet, since otherwise the difference has four nonzero coordinates. Thus the support graph is connected. On 56 vertices the 55 edges must be distinct and form a tree.

Every edge has a leaf endpoint. Otherwise deleting it leaves edges on both sides, but deleting its position from the cyclic order gives a linear list in which every remaining pair of consecutive edges still meets. That is impossible across two components. The tree is a star, since a path of length three would have a middle edge with no leaf endpoint.

On contrasts the two coefficients of each $w_i$ sum to zero. At the common center they must agree from one edge to the next, since the other two coordinates are distinct and $w_i-w_{i+1}$ has weight two. The images thus give one scalar times a permutation on a basis. Symmetry supplies the reverse block. [Steps 2–4 of the scalar argument](VORTEX.md#why-even-the-unknown-scalars-disappear) force every scalar of $X$ to be one given the prescribed four branches. The routes are then ordinary permutations and give an integer graph. Conversely every graph passes every choice of wheel. This is a criterion for the finite search, without an existence assertion.

## What is lost on breaking the cycle

These controls specify linear maps on the basis $e_i-e_0$. They need not satisfy the global equation.

* Omit coverage. Use one center with equal coefficient and just three different leaves in a proper coloring of the input cycle. All 110 weights pass but the rank is three.
* Omit one rim comparison. Use the successive edges of a 56-vertex path with alternating orientation. The shared coefficients of consecutive edges agree, and all slots occur. The end edges are disjoint, so the missing test fails. This example even has full rank.

Thus the cycle enforces consistency on the output supports without imposing a common affine labeling on the matchings. Run `python3 -B check_wheel.py` for the [controls](check_wheel.out).
