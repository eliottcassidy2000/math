# One extra rational odd-power term must be a constant at maximal affine rank

December 10, 2026. This completes the odd case left open by [Parmenides's even-rank proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796909850013869) and complements [Gauss's weighted dimension bound](https://github.com/eliottcassidy2000/math/commit/c385225ac2feaba5a4d9f08eebdc884c39bee297). Over Q, let 2d+1 rational linear forms span rank d, and assume their unweighted m-th powers sum identically to zero for odd m≥3. Then, after reordering, the forms are
    (L₁,−L₁,…,L_d,−L_d,0)
with the L_j independent. The same classification for 2d forms has no zero slot. In particular the degree-m Fermat hypersurface in P^(2d) has exactly (2d+1)(2d−1)!! rational maximal (d−1)-planes. For m=3,d=2 this gives the 15 rational lines on the Fermat cubic threefold (its full geometric line space is the [Fano surface studied by Roulleau](https://arxiv.org/abs/1001.5111)).

For five affine tetrahedral summands, every full rank-two cancellation of the leading cubic consists of two opposite pairs and a constant singleton. For seven, every full rank-three cancellation has three opposite pairs and a constant singleton. After affine centering these are precisely the reflected quadratic forms in those ranks, not independent alternatives to the paired construction. This is a classification of affine methods, not Pollock coverage.

## A single orthogonal defect

For a coefficient field of characteristic zero, write W for the image of the coordinate forms and temporarily discard identically zero coordinates. Take v in W with every remaining entry nonzero and set
    B(x,y)=Σ v_i^(m−2) x_i y_i,     D_w=diag(w_i/v_i).
Polarization gives W⊂W^⊥ for the nondegenerate B and D_w W⊂W^⊥ for every w∈W. Rank d thus requires at least 2d active coordinates.

If exactly 2d are active, W=W^⊥. Choose w separating the different normalized coordinate functionals w_i/v_i; the spectral projections of D_w preserve W and split it into proportionate-coordinate blocks. Each block has rank 1 (v is nonzero on it), and at least two active coordinates because its mth powers must sum to zero on the block alone. There are d blocks, hence d pairs, and over Q opposite forms are the only pair that works at odd m.

Now suppose all 2d+1 coordinates are active. The quotient H=W^⊥/W is one-dimensional and has nondegenerate induced form. After choosing a basis for H, let β(w,x) be the scalar image of D_w x in H for w,x∈W. It is a symmetric bilinear form. Because the diagonal operators commute and are self-adjoint,
    B(D_w x,D_t y)=B(D_t x,D_w y).
On H this says β(w,x)β(t,y)=β(t,x)β(w,y). Thus β has rank at most one. When β=0, the preceding spectral argument with all of W yields d blocks of rank one and at least two coordinates each, hence one block of size three. Its nonzero rational coefficients would contradict Fermat's Last Theorem at exponent m.

Otherwise β is a nonzero multiple of λ(w)λ(x) for a nonzero linear functional λ on W. Put U=ker λ. For each u∈U, D_u preserves W and W^⊥. Choose one u separating the distinct normalized coordinate functionals restricted to U; its spectral coordinate blocks split both spaces and therefore split H. Write W_E for W's restriction to a block E, equivalently its vectors supported on E. The quotient dimension of a block is |E|−2 dim W_E. All but one block have quotient dimension zero, so the even classification splits them entirely into opposite pairs. The unique remaining block has |E|=2 dim W_E+1. On U, all normalized coordinate functionals in this block agree, so dim(U∩W_E)≤1: a vector in this intersection is supported on E and is determined there by a single scalar. As U has codimension one in W, dim W_E≤2. The projected vector v is nonzero on the block, so the only possibilities are exactly three active coordinates of rank one or five of rank two. Rank one is excluded by Fermat's theorem. This step isolates the entire possible odd obstruction in five original coordinates.

## The five-form rational obstruction

On a rank-two binary space, the mth powers from any at most m+1 distinct projective directions are independent by Vandermonde. Merge proportional directions. If m≥5 all groups must cancel individually; at least two distinct groups are needed to span rank two, and five active forms force a group of size three (a singleton never cancels). Again Fermat excludes it. For m=3 the same reasoning applies unless all five directions are distinct.

In the remaining cubic case perform a rational projective change so three directions are ∞, 0 and 1, and write the others a,b, distinct from these and each other. Finite forms have shape A_t(x+t y) with nonzero rational A_t; the last is A_∞ y. Take P(T)=T(T−1)(T−a)(T−b). Comparing x³, x²y and xy² gives a one-dimensional nullspace for the four values A_t³. The nullspace is proportional to 1/P'(t): the degree ≤2 Lagrange interpolation moments vanish. The y³ equation sets the proportionality constant to −A_∞³ because Σ_t t³/P'(t)=1. Thus each P'(t) is a nonzero rational cube.

Now P'(0)=−ab and P'(1)=(a−1)(b−1) are cubes. Multiplying P'(a) and P'(b) and dividing by those two cubes shows (a−b)² is a cube and hence a−b is a cube, by rational prime valuations (−1 is itself a cube). Dividing P'(a)=a(a−1)(a−b) by a−b gives a(a−1) a cube. If a=A/B is reduced, A(A−B)/B² is a cube and A,A−B,B are pairwise coprime. Each is therefore a signed cube. The identity A−(A−B)=B is a nonzero rational solution of Fermat's equation at exponent three, impossible. This excludes the final block and proves the odd classification.

In particular the unweighted obstruction is arithmetic: allowing general rational weights can realize the Vandermonde relation, but the cube-class conditions needed to absorb those weights into rational linear forms do not follow. Over a field admitting nontrivial Fermat triples, the three-coordinate exception also need not vanish.
