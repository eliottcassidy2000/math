# The Session 234 defect-cycle dictionary lifts to exact Hamilton counts

The [parity formula](https://github.com/eliottcassidy2000/math/commit/6480059cb769153e5df5ea1d4930da0bd1388b44) has a positive integer lift for loopless semicomplete digraphs. Mark all reciprocal pairs. Then the exact Hamilton-path count is the sum over collections of vertex-disjoint simple directed cycles, with per-cycle weights

    1  if the cycle uses any marked pair;
    2  if it avoids marked pairs and has odd length;
    0  if it avoids marked pairs and has even length.

The empty collection has weight 1. Modulo two only marked cycles survive. For a tournament this specializes to the usual odd-cycle packing formula. It does not settle the spectrum of the resulting integers.

## Integer determinant cancellation

Use the square-zero vertex ring over **Z**, not F_2. For loopless D with adjacency A write A^* for the adjacency obtained by toggling both directions of each defective pair (reciprocal or missing); equivalently J-A=I+(A^*)^T. The squarefree coefficient of the walk series is the Hamilton-path count. From the [Irving–Omar walk determinant identity](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v32i4p43/pdf/#page=5), transposition and X^2=0 give

    W_D = det(I+X) det(I+XA^*) / det(I-XA).

On a simple directed cycle c, put x_c=product of its vertex variables and l=its length. The two cycle factors are 1+(-1)^(l-1)x_c in the numerator and 1-x_c in the denominator. These factors multiply independently over all simple directed cycles: overlap terms vanish. Inversion of the latter gives 1+x_c. A common cycle has combined coefficient 1+(-1)^(l-1); a cycle only in D gets +1; a cycle only in D^* gets (-1)^(l-1). This is an exact signed expansion for any loopless binary matrix. Finally det(I+X) fills each unused vertex in exactly one way. If D is semicomplete, D^* only removes reciprocal arcs and has no new cycles, giving the positive formula above.

## Exact correction to the mean of two tournament resolutions

If uv is the only reciprocal pair and T_+,T_- are the two tournament resolutions, write H(S) for the Hamilton-path count in a tournament S, with H(empty)=1. Then

    H(D) = (H(T_+)+H(T_-))/2
           + sum_(even cycles c using uv or vu in D) H(D minus V(c)).

Indeed the two resolutions agree on unmarked cycles. Every marked odd cycle belongs to exactly one resolution and has weight 2 there, hence 1 in the mean. Marked even cycles belong to neither weighted resolution sum; restore them at weight 1. Two marked cycles cannot coexist in one packing, and after removing the vertices of a marked cycle the remainder is a tournament. The length-two reciprocal cycle alone contributes H(D minus {u,v}), a positive odd integer. This explains why simply averaging resolutions does not recover the semicomplete count.

For the Session 234 six-vertex examples with one reciprocal pair and H=21, the resolution counts are 17 and 19. The correction from even marked cycles splits into 1 from the two-cycle and 2 from the longer even cycles, giving 18+1+2=21. Independent exact replay across all 16,933 one-reciprocal-pair labelled orientations with orders 2 through 6 verified the displayed identity. For the target 21, there were 96 labelled orientations at order six on a fixed marked pair, all with that same correction split.
