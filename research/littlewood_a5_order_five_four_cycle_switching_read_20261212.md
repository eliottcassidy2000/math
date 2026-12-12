# One four-cycle sign separates the two A5 order-five classes

The [12-vertex projective switching frame](https://github.com/eliottcassidy2000/math/blob/32d83987990be57eb4816d2ae17ea1a70977bb2a/research/a5_minimal_switching_tournament_frame_petersen_darts.md) and [closed-return sign](https://github.com/eliottcassidy2000/translations/commit/caedb52b3a1611dd8c2815af2fdca92a2ce38a55) recover the Petersen-dart and oriented-triangle weights. Neither of those weights separates the two $A_5$ classes of order five. A **single gauge-invariant four-cycle sign** on the same frame does. With a fixed-point count and a choice of which local bit to ask, this recovers the entire conjugacy class.

## The sign

On $\mathbb P^1(\mathbb F_{11})$, choose nonzero representatives and write $S_{ab}=\chi(\det(v_a,v_b))$ for distinct vertices, where $\chi$ is the quadratic character. When $g$ has order five, choose either of its fixed vertices $a$ and any nonfixed vertex $x$. Define
\[
 B(g;a,x)=S_{x,gx}S_{gx,a}S_{a,g^2x}S_{g^2x,x}.
\]
Each vertex appears twice, so arbitrary vertex-sign switches cancel. The definition does not use a choice of signed lift of the permutation.

Conjugate the two fixed points to $\infty,0$ by a determinant-one projective map, choosing $a=\infty$. This is possible by scaling representatives of the two fixed lines to form a determinant-one basis. The action is $x\mapsto rx$ for a nontrivial square $r\in\mathbb F_{11}^\times$ with $r^5=1$, and $x\ne0,\infty$. Equivalently the four-cycle read is the product of the two signed triangles $(a,x,gx)$ and $(a,x,g^2x)$: their shared arc is squared, and the two reversed directions in the four-cycle cancel. In affine coordinates this gives
\[
 B(g;a,x)=\chi\bigl(x^2(r-1)(r^2-1)\bigr)=\chi(1+r).
\]
The result is independent of $x$; choosing the other fixed point inverts $r$ and does not change the sign, since $r$ is a square. The nontrivial order-five multipliers are $3,4,5,9$ in $\mathbb F_{11}$. The sign is positive for $r=3,4$ and negative for $r=5,9$. These are the two inverse pairs, and squaring takes each pair to the other. Since an $A_5$ 5-cycle is conjugate to its inverse but not its square, this separates exactly the two conjugacy classes. One can equivalently label them by trace squared $9$ and $5$ in the determinant-one lift, but no numeric coordinate or trace is needed to compute the four-cycle sign on the frame.

## One adaptive extra bit after the count

The fixed-point count is 12 at identity, 0 at orders two and three, and 2 on the order-five classes. At count zero, use the existing closed two-return bit: an involution has a two-cycle with negative lift sign product, whereas an order-three element has no two-cycle. At count two, use the four-cycle bit above. At count twelve there is nothing to distinguish. Thus after the fixed count, at most one adaptive local bit gives the full class. The bare signed permutation cycle type cannot give the five-class bit: choose the lift of order five, then both classes have two fixed vertices and two five-cycles, all with positive cycle product.

The extra bit is a signed class contrast, not a positive proper-coset permutation register. Over $\mathbb C$, the difference of the two degree-three icosahedral characters is, up to class naming, $\sqrt5$ times this sign extended by zero off order five. Thus the frame observes the split that the positive dart weights forget, but this does not by itself provide a positivity argument or a new Riemann-hypothesis implication.

## An invariant scalar with no adaptive branch

To combine this with [the quadratic spin read](https://github.com/eliottcassidy2000/math/blob/e4301dff8140d3547689564475b3523b0880c558/research/a5_one_quadratic_spin_read_quaternionic_frame.md), let $M$ be the signed permutation matrix and set $S_{ii}=0$. Sum the four-cycle read over all fixed $a$ and all $x$, using zero for degenerate walks. The sum $B_\Sigma$ is zero at identity (all walks degenerate) and at orders two and three (no fixed $a$), and is $\pm20$ on the two order-five classes (two fixed points and ten other vertices). Consequently
\[
 \operatorname{tr}(M^2) + B_\Sigma/20
\]
takes the five distinct values $12,-12,0,1,3$. It is independent of switching and of the global choice of lift. More explicitly, $B_\Sigma=\sum_{a,x,y,z}M_{aa}^2M_{yx}^2M_{zy}^2 S_{xy}S_{ya}S_{az}S_{zx}$ is a degree-six polynomial in the signed action entries with the frame fixed. This is an upper bound on polynomial degree for a full class read, not a degree-optimality claim. An exact enumeration using the frame's two published generators gives a group of order 60 and signs $+1,-1$ on 12 elements each, independent of the choice of allowed $a,x$.
