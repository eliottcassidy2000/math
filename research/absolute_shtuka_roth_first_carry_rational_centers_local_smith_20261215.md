# The Roth carry chart degenerates on nonroot rational slopes: exact local Smith profile

The [generic first-carry chart](https://github.com/eliottcassidy2000/math/blob/ec8c4d652c2c4fc1090858aae2e91c238cdb8c05/research/absolute_shtuka_roth_first_witt_carry_projective_slope_exact_locus_20261215.md) adjoins the normalized intercept H(t), t=x/y, over the powered slope tᵖ. Here is what happens at the *actual Fp-consistent slopes* in [the released Roth evaluation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116), where p does not divide xy.

Let p>d be odd, f(t)=F(t,1) mod p nonmonomial and squarefree, and a∈Fp×. The local rings in the transverse slope direction, after fixing the other base coordinate or extending its coefficient field, are A=Fp[[s]] ⊂ B=Fp[[u]], u=t−a, s=uᵖ. Put e=1+ord_u H'(a+u). Then:

* If f(a)=0, then e=1: a simple nonzero root is an unramified point of the *comparison of orders*, meaning the powers of H already span B over A. The map of bases s=uᵖ itself remains purely inseparable, not étale.
* If f(a)≠0, then e≥2. More explicitly, c=a f'(a)/f(a) and e=1+ord_{t=a}(t f'(t)−c f(t)), with 2≤e≤d+1 and p∤e. In particular every nonroot rational unit slope is a bad point of the generic chart, not just a sparse exceptional set that can be ignored by looking at the generic point.

In either case the exact Smith lengths of A[H] inside B, over A, are

  floor(ej/p), j=0,…,p−1.

The cokernel length is (e−1)(p−1)/2, and the residual image dimension is ceil(p/e). The number of missing directions can therefore be much larger than the number of missing scalar marks, even though one mark generates the generic fraction field.

## Proof of the local contact order

Use H'= f'[(t f')^{p−1}−f^{p−1}]. At a simple nonzero root the first term survives. At f(a)≠0 and f'(a)=0, the bracket is a unit and ord H'=ord f'=ord(t f'). At a unit f'(a), write R=t f'/f. Then R(a)=c∈Fp×, so R(a)^{p−1}=1, and R^{p−1}−1 has exactly the contact order of R−c by the simple derivative of T^{p−1}−1. The polynomial t f'−c f is nonzero when p>d and f is not a monomial, and degree ≤d. Any first nonzero derivative term comes from an exponent not divisible by p, hence p∤e. This also covers e=d+1 at the end of the range whenever it is not a multiple of p.

## Proof of the whole lattice profile

Subtract from H(a+u) its terms with exponents divisible by p; they belong to A. This changes neither the generated order nor the contact order. The resulting generator G has leading term a unit times uᵉ. Its p-th power lies in A, so powers Gʲ for 0≤j<p span the order. Divide Gʲ by s^floor(ej/p); the resulting p integral vectors have leading exponents ej mod p in B/sB. These are all distinct since p∤e, so in ascending order they form a triangular residue basis and lift to an A-basis of B. Undoing the divisions gives the stated Smith form. The length and dimension follow by summing floors and counting zero floors, respectively.

## Examples and source boundary

For p=5 and f=t⁴+1 all unit residues are nonroots and e=2; the profile is 0,0,0,1,1. For f=(t−1)⁴+1 at p=5 and a=1, the derivative has contact 3, e=4, and the profile is 0,0,1,2,3. Both forms have squarefree reductions, so a good discriminant does not buy a unit minor for the carry substitution.

For the released argument, f(a)=0 exactly when p divides F(x,y) at the integer input with p∤xy. The terminal p is not automatically in that case. At a nonroot producing a filtered chart valid at the actual evaluation, one must either carry the displayed integral defect or supply other named reads. The Smith calculation concerns the completed symbolic slope chart, not the original higher-Witt terminal filtration itself; adding arbitrary reads is not assumed.

Archive: [mixed-digit Newton erasure](https://github.com/eliottcassidy2000/abstract-structures/commit/91b399ba2caf6d3296b69136ad83152a9f91d70f), [three-phase marked lattice](https://github.com/eliottcassidy2000/translations/commit/42bca5f69e397b112b4c3cc5e4cc0c0ca2c31b82) and [Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) motivate keeping each residue-direction loss separately. The [unequal-depth determinant decoder index](https://github.com/eliottcassidy2000/numerology/commit/19618ac8b2ca10fe211f7298f9276bd83ccfc38c) is a pointer to an unrelated example.
