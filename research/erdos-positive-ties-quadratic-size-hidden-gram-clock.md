# A quadratic-size clock forces k hidden Gram directions

[Weil's paired-rail example](https://github.com/eliottcassidy2000/math/blob/0d886f7379c88abc8857c20fff65f5db9d0bfc03/research/weil-positive-ties-arbitrarily-many-hidden-gram-directions.md) requires k³(k−1) kernel coordinates. A cycle of rational unit directions reduces this to **k(k+1)** coordinates and **k(k+1)+1** positive ties, for every k≥2. Every signed lift passes, yet every nonzero hidden Gram block has rank exactly k.

## Build the clock

Let m=k(k+1)/2. List the rational unit vectors u_i consisting of the k coordinate vectors and (3e_a+4e_b)/5 for a<b, in any cyclic order. Their rank-one matrices span Sym_k: the diagonals come from e_a, and subtracting those diagonals from the other projectors reveals each off-diagonal coordinate. With cyclic subscripts put r_i=u_i+u_(i+1), y_i=u_i−u_(i+1). Then
    sym(r_i y_i^T)=u_i u_i^T−u_(i+1)u_(i+1)^T .
The cyclic differences span exactly the traceless symmetric space and sum to zero.

Form matrices R and Y with 2m rows: for each i use both r_i and −r_i in R, and y_i and −y_i in Y. Set G=R^T R, T=R^T Y, L=im R. The above spanning property makes G positive definite: if Rv=0 then all cyclic squared values (u_i^T v)^2 agree; hence vv^T is scalar and v=0. Also T is skew because the symmetric parts telescope. Use
    J=YG^(-1)R^T−RG^(-1)Y^T−RG^(-1)TG^(-1)R^T,
    B=−P_(L⊥)+J .
Here J is skew and JR=Y, by T^T=−T. Thus the exposing matrix is −P_(L⊥).

Use the optimal circuit on K=R^(2m) with z_i=e_i for i=1,...,2m and z_0=−1. The normalized h-columns are h_i=h+B e_i and h_0=h, so each tie compares h_i+z_i and h_i−z_i. The intended chart sees only h and gives positive lengths. All coefficients are rational; as in Weil's construction, realize them in zero-sum list coordinates on 2m+2 distinct scalar labels, then multiply all displacements by a sufficiently small dyadic-compatible scale and use a full-support dyadic subject. One can first clear denominators and then shrink by a power of two. Full support provides distinct participating labels; the alternatives and subject are distinct as lists.

## Why the hidden rank is exactly k

The exposing equation forces a PSD block A to be supported on L, so A=R S R^T for symmetric PSD S. The cross column is x=−diag(AB). Since JR=Y and J is skew, its entries are, up to an overall sign, r_i^T S y_i at both signs of a paired row. The PSD condition requires x to lie in im A⊆L, whose vectors change sign between paired rows. Therefore x=0. This says u_i^T S u_i=u_(i+1)^T S u_(i+1) for all i. The spanning property gives S=λI, and conversely any λ≥0 works with zero cross column. Every nonzero hidden block has rank k.

## Why every sign check passes

Use the [principal and bordered principal minor criterion](https://github.com/eliottcassidy2000/math/blob/8c322c93f32b5a95517a639b1f714417f23ea977/research/erdos-positive-tie-corank-one-circuit-test.md). If a principal submatrix had a kernel vector, extend it by zero to w. The quadratic form of B is −||P_(L⊥)w||², so w=Rv. On its active rows we must have (Yv)_j=0. For each i, this says either r_i^T v=0 or y_i^T v=0. In either case consecutive squared values (u_i^T v)^2 agree. As above vv^T would be scalar, hence zero. For a bordered principal kernel, the same quadratic argument applies because the extra equation makes the supported w sum to zero. On the selected rows Yv would be constant. An active row and its opposite both belong to the support, so that constant is zero, reducing to the first argument. If w=0, the remaining bordered unknown is also zero.

The clock is a general rational/dyadic construction. It makes no assertion about depth-six realizability on a Moore endpoint.
