# The characteristic-three seam: zero-mask invariance gives 27 flats, not nine

[Fermat's full-scalar-invariant theorem](https://github.com/eliottcassidy2000/math/blob/8a1f7231c85110d8a19070198d2d128e6a567040/research/fermat_translation_invariant_seam_cubic_quadratic_20261213.md) is quadratic over odd prime fields. Here we weaken the hypothesis: simultaneous translation preserves whether the label is zero, but may change a nonzero label. The weaker condition has a strictly better minimum over F_3.

For V=F_3^r let z(x) be an arbitrary covector at address x. The label of the unordered pair is
$$
 E_z(x,y)=(z(y)-z(x))\cdot(y-x).
$$
Assume its zero/nonzero flag depends only on y−x. For r≥3 and N=3^r, the exact minimum possible number of zero pairs is
$$
 \frac N2\left(\frac N{27}-1\right)=27\binom{N/27}{2}.
$$
Every minimizing mask consists of exactly 27 parallel affine codimension-three flats, with zero pairs precisely inside the flats. Every such mask is attained, so the number of named minimizing masks is the Gaussian binomial [r choose 3]_3. In rank three the minimum is zero. In ranks one and two it is also zero. This is a theorem for translation-invariant masks, not for arbitrary masks. Over F_3 the stronger full-scalar hypothesis has N/2·(N/9−1) as its minimum for r≥2.

## An elementary zero-free rank obstruction

A zero-free row map in m variables would give an N-by-N matrix E with diagonal zero and no zero off-diagonal entry. Its ordinary matrix rank is at most 2m+2: the label expands as
$$
 x\cdot z(x)+y\cdot z(y)-x\cdot z(y)-y\cdot z(x),
$$
a sum of two rank-one terms and two terms of rank at most m. Over F_3 the entrywise square is J−I, where J is the all-ones matrix. This is invertible, because J²=NJ=0. The square of a rank-s matrix has entrywise rank at most s(s+1)/2, by writing it as a sum of s rank-one terms and expanding. At m=4 this would force 81≤55, impossible. In particular every four-dimensional subspace of directions meets the zero set: otherwise the covector map restricted to that subspace, with forms restricted to its tangent space, would be zero-free there.

## Construction in three variables

Use the following characteristic-three specialization of the [Thas–Kantor ovoid coordinates](https://link.springer.com/article/10.1007/s10801-026-01570-3#Sec5) described by Bartoli, Durante, Grimaldi and Timpanella. Over any finite field of characteristic three take a nonsquare μ and put
$$
 z(x,y,w)=(-x^3/\mu+xy^2+yw,\;-\mu y^3+x^2y-xw,\;w).
$$
For difference (a,b,c), direct expansion in characteristic three gives the useful complete square
$$
 E=\bigl(ay-bx-c\bigr)^2-\frac{(a^2-\mu b^2)^2}{\mu}.
$$
If (a,b) is nonzero, the term being subtracted is a nonzero nonsquare and cannot equal the first square. If a=b=0 and c≠0 the label is c². Thus in three dimensions every nonzero direction is nonzero at every basepoint, although the labels can vary. For instance over F_3, direction (1,0,0) has label 1+y², taking both nonzero values. Pull the construction back by any rank-three linear quotient and pull each assigned covector back by the dual map: the zero directions are exactly the kernel. This gives all stated masks.

## A short blocking proof and the general dictionary

For an odd prime p, if a given nonzero d is a zero direction, then (z(x+d)−z(x))·d=0 for every x. The projection z(x)·d is periodic by d, hence by kd, and every nonzero scalar k in the prime field is represented by an integer. Thus the zero directions form a union of projective points. Let Z be those points.

More generally let t be the greatest possible zero-free dimension over the base field (finite by the rank bounds below). No rank-(t+1) direction subspace can be disjoint from Z. Take a vector subspace W of maximum dimension k disjoint from Z outside zero. Every projective point in V/W has a preimage in Z; otherwise its inverse image extends W to a larger disjoint subspace. Hence
$$
 |Z|\ge \frac{Q^{r-k}-1}{Q-1}\ge \frac{Q^{r-t}-1}{Q-1},
$$
where Q is the field size. At equality, for any point outside Z, choose a maximal disjoint W containing it. The same counting forces dim W=t, and projection is bijective on Z. If two distinct points in Z spanned a line containing a missing point, extend that missing point to such a W. The two Z points project to the same projective quotient point, contradicting bijectivity. Therefore Z consists of all projective points of a vector subspace, of codimension t. The empty case r=t is the zero subspace. Counting oriented directions and dividing by two gives the general optimum N/2·(N/Q^t−1), and every equality mask is a pullback of the partition into quotient fibers. The zero-free map in dimension t attains it by pullback. This reduces the prime-field sector to a finite-dimensional existence threshold. Over p the same entrywise-power argument with exponent p−1 bounds the rank by binom(2m+p,p−1), which is eventually smaller than p^m. For example it gives t≤4 at p=5; it does not decide the zero-free rank-four case there.

In projective terms the threshold is an ovoid question. The points (1,x,z(x),x·z(x)) lie in the split quadric Q(s,x,u,t)=st−x·u and have pairwise polar product E_z. Add the point (0,0,0,1); it pairs nontrivially with every finite point. A zero-free map gives Q^m+1 mutually nonorthogonal singular points, equivalent by generator incidence to an ovoid. Conversely, choose a point of an ovoid as this infinity point and normalize each other point's first coordinate to one. No two can have the same x, since they would be orthogonal; there are Q^m of them, so they yield exactly a graph of the required kind.

## Extension fields of characteristic three

Over F_{3^e} the same optimum with 27 replaced by Q³ holds in the sector where zero/nonzero labels are invariant under both simultaneous translations and multiplication of the difference by a nonzero field scalar. The latter is a separate hypothesis for extension fields, used for Z to be a union of projective points; it is automatic over F_3. For the rank obstruction in dimension four use E raised entrywise to Q−1. It is the Schur product of the e Frobenius twists of E squared, since Q−1=2(1+3+...+3^(e−1)). Frobenius preserves rank and Schur product ranks multiply as upper bounds, by rank-one expansions. Thus its rank is at most 55^e, less than Q^4=81^e, again impossible for J−I. The three-variable map and the projective blocking argument apply without change. Translational invariance alone over a proper extension field, without the projective flag condition, is not asserted here.

Run replay.js with Node. It checks the complete-square identity and the pulled-back zero flags over F_3 and F_9, as well as the blocking and equality count in projective rank four over F_3. The general rank and blocking bounds are analytic.
