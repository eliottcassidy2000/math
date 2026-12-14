# Hall leakage is NP-complete on subcubic Hamiltonian outerplanar graphs, with no unary exits

Strengthens the [width-two reduction](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md). Every row now has exactly two positive rational coefficients, and the shared-exit graph has maximum degree three, a supplied Hamiltonian cycle, and a supplied width-two decomposition. The promise is still that the ratio is at least one; testing equality is NP-hard. Complexity is for the finite Hall model.

## Give each ratio gate a subcubic skeleton

Use the original gate G_s and its notation m=(1+s)/2, d=1/4, a=m+d, b=1+d and c=-(1+m). Write its interior in the physical coordinate Z=-z. The gate's unary penalties on x,y,Z are (1-a)|x|, (1-b)|y|, c|Z|, all strictly negative in coefficient even at s=1. Keep the earlier formula also for s=1: its two wells coalesce and it implements only y=-x. Thus any subset-product instance can be padded by a harmless factor 1 if necessary to have an odd number of gates.

For each terminal build a private chain of four new vertices:

    x -- h -- u -- h' -- u'     and     y -- k -- v -- k' -- v'.

On each chain edge place the two-parent row M|X+Y|, where M=10+3s. For zero chain error, (h,u,h',u')=(-x,x,-x,x), and likewise on the other side. Put the four remaining rows on this skeleton:

    |u+v|,   |s u'+v'|,   a|u'+Z|,   b|v'+Z|.

Give each of the eight new chain vertices net unary -|coordinate|/32. Increase the unary coefficient at each original terminal by 4/32. Leave c|Z| alone. All net unaries are still strictly negative; there are no actual unary output rows. At a coherent copy assignment, the new unaries cancel the added adjustment and the whole trial cost equals exactly G_s.

## Force the copy without forbidding any real-valued assignment

Write E_x for the sum of the four absolute errors |X+Y| on the x-chain, and E_y analogously. Every copy differs from its coherent alternating value by at most the relevant E by telescoping. Relative to the coherent copy assignment with x,y,Z fixed, all non-penalty terms change in total by no less than

    -(1+s+a+4/32) E_x - (2+b+4/32) E_y.

This is just the reverse triangle inequality on each physical term. Our choice of M exceeds both coefficients, so an incoherent copy gives **strictly greater** cost than a coherent copy with the same x,y,Z. Thus the replacement is pointwise nonnegative, and it has precisely the old zero relation, with all copies forced. In particular nothing can be hidden inside a gate at zero boundary.

Concatenate the gates and close the odd-length chain by |x_N+T x_0|. Every vertex still has a strictly negative net unary coefficient; at a shared terminal the coefficients from the adjacent gates add. The negative unary coefficients are precisely a strictly positive source norm's weights, not unary exits. Rescale each coordinate by its weight as before to obtain the ordinary l1 norm. All rows retain exactly two positive rational entries and polynomial bit length. The exact cover argument and membership in NP are unchanged.

## The graph is outerplanar and Hamiltonian

In each gate take the full terminal path

    x, h, u, h', u', Z, v', k', v, k, y.

After concatenation, close these paths using the single closing row. This is a Hamiltonian cycle. The only chords per gate are u-v and u'-v', nested along the displayed path; chords from distinct gates lie in disjoint segments. Place vertices on a convex polygon in this order to get an outerplanar embedding. The four fork vertices have degree three; all other vertices have degree two. A noncrossing triangulation of the remaining polygonal faces gives a standard width-two decomposition by its triangle bags and weak-dual tree, explicitly in polynomial time. The graph is simple and 2-connected. Thus neither vertex-cut decompositions nor bounded degree nor eliminating unary exits removes the exact gain obstruction.
