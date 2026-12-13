# Exact row geometry of the optimal 64-row seams

[Littlewood’s theorem](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) settles the unrestricted optimum at 224. In the [equality classification](https://github.com/eliottcassidy2000/math/blob/881903fd3bc00ac8b387f112e6ceff4394d41359/research/a203069_wheel_density_and_exact_dyadic_resets_20261213/EQUALITY64.md), a minimum error mask is determined by a three-space W: a pair x,y fails exactly when x+y∈W. The coordinate system is fixed throughout.

The minimum number of covector rows needed to move between representatives of two distinct optimal masks W and U is **32, 48 or 56**, when dim(W∩U) is respectively 2, 1 or 0. The minimum holds starting from *every* representative of W. More generally for three-bit-pullback masks on F₂^n, n≥6, if W,U have codimension three and h=dim W−dim(W∩U), the corresponding distance is 2^n(1−2^(−h)). No claim about optimality in higher dimensions is needed.

## Lower bound: unchanged rows form a rook packing

In the difference of the masks, exactly the directions in W△U are toggled. On any two unchanged rows the comparison cannot toggle, irrespective of gauge. Let I=W∩U and h=dim W−dim I. In each coset of W+U, quotient by I and identify the two complementary h-spaces with a square of side 2^h. A pair in that coset has direction in W△U exactly when its two points occupy different cells in the same row or the same column. The unchanged set can therefore meet at most 2^h cells per coset, each with at most |I| points. Summing gives at most 2^(n−h) unchanged rows.

## Upper bound: realize an entire maximum rook packing as unchanged

The following certificate gives each possible six-bit case. Write rows (a,b,t,z) where a,b use h bits and t,z each use 3−h bits. The two three-spaces are the a,z and b,z coordinate spaces. Choose unchanged rows b=f_t(a), with z free. The list below gives the permutation tables in increasing t, and each table is indexed from zero:
```
h=1 : (0,1), (0,1), (0,1), (1,0)
h=2 : (0,1,2,3), (0,2,3,1)
h=3 : (0,1,3,4,5,6,7,2)
```
The last table is cubing in F₈ in the basis 1,X,X² mod X³+X+1. Each family picks one whole cell per row and column in every rook board.

Set u_x=0 on the listed unchanged rows. For each other x, take the unique six-bit covector u_x with u_x(x+y)=1_{x+y∈W△U} for every unchanged y. The [exact certificate replay](https://github.com/eliottcassidy2000/math/blob/51ed19cc8e5ce63f09b7e2317471512b61304c0b/research/replays/seam_optimal_mask_row_distances.mjs) enumerates just 64 possible covectors per exterior row. It verifies existence, uniqueness, nonzero exterior changes, and the equation (u_x+u_y)(x+y)=1_{x+y∈W△U} for all 2,016 pairs in each of the three cases. This is an explicit finite construction, not a conjectural optimization search. Adding u to **any** assignment for W gives an assignment for U.

An invertible linear change of named addresses transports the certificate to any ordered pair of subspaces of the same intersection dimensions. For n≥6, quotient both subspaces by any (n−6)-space contained in I, pull the six-bit correction back, and count all equal-size quotient fibers. This realizes the lower bound in all asserted dimensions.

The distance concerns rows of the covector chart, not the Hamming distance between the two error masks, nor an edit distance after independently relabeling each board. A changed three-space can leave exactly half the rows untouched even though the new minimum is the same. In the transverse case it can leave only one eighth untouched.
