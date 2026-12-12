# Fixed-basis graph-square classification on the semisimple sector

Work over F2 in the given vertex basis, so a graph root means a symmetric zero-diagonal matrix A with A²=G. The [similarity-type theorem](hadamard_mod2_graph_adjacency_square_similarity_classification_20261212.md) has two different outcomes when the labels are held fixed:

* If G is symmetric and semisimple, its similarity criterion is sufficient *in the prescribed basis*. There is an explicit root and a parameterization of all roots.
* Already in the rank-one nilpotent stratum, the labels matter. The rank-one target uu^T has a graph root precisely when u has nonzero even weight and omits at least one vertex (assuming u is nonzero). Thus the all-ones 4x4 matrix has an allowed similarity type but no graph root in its own basis.

## Semisimple construction

Fix the standard dot product beta. Orthogonally split by the irreducible factors of the minimal polynomial of G. A root necessarily commutes with G and respects this split. On a primary piece V, the operator G is scalar lambda in the field K=F2[lambda]. There is a nondegenerate symmetric K-bilinear form b defined by

    Tr(a b(x,y)) = beta(a x,y)   for all a in K.

The field trace pairing is nondegenerate and self-adjointness of G gives K-bilinearity on both sides. A K-linear self-adjoint operator B is beta-alternating exactly when b(x,Bx)=0 for every x: scaling x by all K-scalars and using the trace proves the converse.

Let s be the unique square root of lambda in K. Any root on V is sI+N with N²=0, N self-adjoint. Define w by

    b(w,x) = sqrt(b(x,x)).

The necessary and sufficient alternating condition is b(x,Nx)=s b(x,x). Since ker N=(im N)^perp, this forces sqrt(s)*w to lie in im N; the image is totally isotropic by N²=0. When s is nonzero it forces b(w,w)=0. Conversely, if b(w,w)=0 then

    N x = s b(w,x) w

works, including w=0. On the zero primary simply take N=0. To compute b(w,w), split off norm-one lines until the remaining form is alternating. Each line contributes 1 and the alternating remainder has even dimension. Thus b(w,w) is exactly dim_K(V) modulo 2. This gives precisely the even multiplicity test for each nonzero irreducible; no additional labeled obstruction appears for semisimple targets. In coordinates the formula produces a loopless graph adjacency directly in the prescribed basis, without replacing G by a similar matrix.

## All roots, including the free parameters that counting sees

For each primary choose a totally isotropic subspace W with sqrt(s)*w in W, and fix a basis e_1,...,e_l of W. For any invertible symmetric l-by-l matrix C define

    N x = sum_(i,j) e_i C_ij b(e_j,x).

Require diag C=(a_1²,...,a_l²), where sqrt(s)*w=sum a_i e_i. This is equivalent to the alternating requirement, and every root arises uniquely from W and C in the chosen bases. In particular this gives an exact count as a sum of elementary weights over isotropic subspaces, multiplied independently over primaries.

For field size q, let E_d count invertible alternating matrices of size d (E_0=1, E_d=0 for odd d; for even d the usual basis count is |GL_d(q)|/|Sp_d(q)|). A zero specified diagonal has weight E_l. A nonzero specified diagonal may be moved to (1,0,...,0) by congruence. Write the matrix as [1 v^T; v B] with B alternating. For odd l, B must be nonsingular and v is arbitrary, giving q^(l-1) E_(l-1). For even l, B must have a one-dimensional radical and v must be nonzero there, giving (q^(l-1)-1) q^(l-2) E_(l-2). These formulas follow by the Schur complement (B inverse is alternating when B is invertible) or by splitting off the radical.

## Rank one: exactly when the reference vertex is missing

Let G=uu^T with u nonzero. For odd weight, G is a rank-one nonzero projection; the even-multiplicity test forbids it. For even weight, G²=0. If u omits a vertex i, take v to be the ith unit vector and set A=uv^T+vu^T. Squaring gives uu^T because v^T v=1, u^T v=0 and u^T u=0. This root is the star from the omitted vertex to the support, ignoring unused vertices.

If u=1 and the order is even, any putative A must satisfy A1=diag(A²)=1. Hence A²1=1, while G1=0. This obstruction is labeled: at order 4 the candidate G=J and the square of the three-vertex path plus an isolated vertex both have one size-two nilpotent chain and two size-one chains. The second is a literal square, the first is not. More generally any candidate must preserve the identities A^k 1=diag(G^k) and G diag(G^k)=diag(G^(k+2)), which carry information about the distinguished dot-product vector rather than Jordan data alone.
