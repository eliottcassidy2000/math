# The first ternary lift decides every precision

Continue [Gauss’s weight-76 plane](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md) and [Lagrange’s equality classification](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md). All claims are conditional on Moore-57; none produces the equality shadow or solves its ambient lift problem.

Let L be the zero-sum integer address lattice, B=A+8I, and V=L/3L. On L, B²=15B. Put K=ker(B:V→V), I=im(B:V→V), so I⊂K. For x in K choose a centered integer representative w; set

    β(x) = Bw/3 modulo 3, taken in K/I.

It lands in K because B(Bw/3)=5Bw. Changing w by 3u changes the answer by Bu, so it does not depend on the lift. If x=Bu mod 3, choose w=Bu and get 5Bu, zero in K/I. Thus β acts on K/I, and β²=5β=2β over F₃, with distinct roots 0 and 2. The dot product on V is nonsingular (3250 is a unit mod 3); symmetry gives I=K^⊥, so K/I is nondegenerate and β is self-adjoint there by symmetry of (Bw)·v/3 on centered representatives w,v in the shadow kernel.

- A shadow lifts to the −8 leg modulo 9 iff β(x)=0, since correction by 3u adds the image of Bu.
- It lifts to the +7 leg modulo 9 iff β(x)=2x in K/I, by applying the same calculation to B−15I.
- A shadow lifts to both if and only if it belongs to I. Every shadow is a sum of one from each liftable class, and the two classes become perpendicular complementary spaces in K/I. A mixed nonzero pair of components lifts to neither leg.

Most importantly, passing modulo 9 already gives a *single rational exact eigenvector integral at 3* with the original shadow. If B w is in 9L, take w−Bw/15; the correction is a multiple of 3 in the localization at 3, and B annihilates the result. For the +7 leg project instead using Bw/15, since (B−15I)w is in 9L. This gives compatible continuations to all higher powers of 3. It does **not** keep the entire mod-9 vector or its support; the statement concerns lifting the original mod-3 shadow. Thus higher precision can still matter for optimizing the number of newly used sites.

For the conditional weight-76 shadow z with signed triple indicator t, β([z])=[t], and β([t])=2[t]. The +7 obstruction holds since t−2z pairs with z as −2·76≠0 mod 3 whereas I is orthogonal to K. The −8 lift exists at one higher precision and *all precisions*, or at none: the exact unresolved test is whether [t]=0 in K/I. This also explains why dividing in the integral two-rail plane does not settle the ambient question.
