# Binary hyperbola: all-degree semilinear homology, even-degree equivariant Morse obstruction

2026-12-23. Extends [binary hyperbola Jordan law](https://github.com/eliottcassidy2000/math/commit/11c03a1e2967e0b53bde0ebf01684d94aca2c112), [cyclic tournament arc module](https://github.com/eliottcassidy2000/math/commit/114b44c72a2480234a07e8b2a7b4c6241ee8f6ef), and peer odd-degree Frobenius closure. The semilinear action is genuinely different in even extension degree. We prove homology compatibility for ALL degrees s>=3, but identify a precise obstruction to an equivariant quadratic change of algebra coordinates when s is even. This does not decide the full image module in even degree.

Let q=2^s and A=F_2[(F_q)^2], the additive group algebra. Write
    N = 1 + sum_(a != 0) [(a,a^-1)].
Multiplication by N squares to zero. Let G=F_q^* act on additive labels by (x,y)->(g x,g^-1 y) and let F be simultaneous squaring. They preserve N. The group Gamma=G semidirect <F> is the full indicated semilinear group (use c=1).

## 1. The filtered calculation gives actual homology, not just its dimension

Extend coefficients to a splitting field k containing F_q. Let I be the augmentation ideal. The associated graded is the square-zero polynomial algebra in 2s degree-one generators. Choose eigenbasis u_i, v_i, i mod s, with weights +2^i and -2^i under G. Actual F sends each index i to i-1. To see this directly on degree one, identify k tensor_F2 F_q with k^s using coordinates z tensor x -> (z x^(2^i))_i. Multiplication by g is diagonal, field squaring shifts the components, and coefficient Galois squaring rotates them in the opposite direction with the scalar squaring. Use the same chart on the inverse-scaling axis.

The leading term of N is precisely Q=sum_i u_i v_i. Constant and linear coefficients cancel. Pure quadratic coefficients vanish: projecting onto either axis gives sum of ALL its group elements, exactly the highest augmentation monomial, which has degree s>=3. In the mixed part, sum a^(2^i-2^j) equals 1 if i=j and 0 otherwise (odd-order multiplicative group), giving Q.

Multiplication by Q on gr_I A is the tensor differential of s two-variable factors. Each factor has homology span(u_i,v_i), both in degree one; its other two basis elements form the chain 1 -> u_i v_i. Thus the graded homology is concentrated *entirely* in total degree s, with basis choosing u_i or v_i in each factor.

We do not need an equivariant Morse cleanup or Maschke's theorem. Here is the elementary finite filtration argument. For N-closed z of leading degree d, its leading term is Q-closed. If d!=s it is Q-exact, and subtracting N times its Q-preimage raises the leading degree. Hence every N-homology class has a representative in degree at least s. Conversely any degree-s Q-cycle lifts to an N-cycle: N of its current lift starts in degree >s+2, and its leading term is Q-closed by N^2=0. It is therefore Q-exact in that degree. Correct the lift at degree two lower, raising the error degree, and repeat; the finite augmentation filtration terminates. Finally if Ny has order at least s, eliminate any leading Q-closed term of y of degree below s-2 by a correction Nw (which leaves Ny unchanged), using vanishing graded homology there. Then the degree-s leading term of Ny is Q-exact. Thus taking the degree-s part induces an actual isomorphism of homology modules, equivariant for all filtration-preserving actions commuting with N. The argument works over F_2 itself, so it also handles the nonsemisimple Frobenius subgroup at even s.

## 2. Exact identification with the named field-point module

The homology basis above is indexed by sign strings, with G weight
    sum_i epsilon_i 2^i = 2b-(q-1)
where b is the binary integer marking the plus signs. All weights modulo q-1 occur once, except zero occurs twice (the two constant strings). Actual F rotates the bits downward, and coefficient Galois squaring rotates them upward. On the permutation module k[F_q] for x->g x and x->x^2, use Fourier basis
    e_j = sum_(x!=0) x^(-j)[x], j mod q-1,
plus the origin basis element. These have G-weight j, F sends e_j to e_(2^-1 j), coefficient squaring sends e_j to e_(2j), and both origin and e_0 are fixed by both actions. Match the sign string to e_(2b mod(q-1)), taking one of the two constant strings to the origin. This is an explicit Gamma-equivariant isomorphism over k respecting coefficient Galois descent, hence

    ker(N)/im(N) ~= F_2[F_q] as a Gamma-module, for every s>=3.

In particular dimension q and rank N=(q^2-q)/2 follow directly without assuming the quadratic conjugacy. At odd s the prior image-is-unordered-pairs result follows by splitting the module exact sequences (the semilinear group has odd order). At even s, homology is still the point module, but semisimplicity cannot be invoked to cancel it in those sequences.

## 3. New obstruction: no equivariant algebra Morse conjugacy for even s

Choose actual square-zero algebra generators u_i in the x-axis augmentation ideal of G-weight 2^i, and v_i on the y-axis of weight -2^i. The eigenspace lifts exist by averaging over the odd-order G; choose one lift and rotate by F, so F indeed permutes the generators cyclically (origin and s-th power are exact). Their linear parts are the specified basis and hence they generate by the finite augmentation filtration. Put Q=sum u_i v_i in these actual coordinates.

Suppose Phi is an algebra automorphism commuting with G and F, and Phi(Q)=N. Project to the x-axis by setting all v_i=0. A pure u-monomial has weight the sum of a subset of 1,2,...,2^(s-1). These subset sums are distinct as integers, from 0 to q-1. Thus the pure u part of Phi(u_i) must be alpha_i u_i, and that of Phi(v_i) must be beta_i product_(j!=i)u_j. The weights uniquely determine these monomials because +/-2^i are nonzero modulo q-1. Hence the pure x projection of Phi(Q) is

    (sum_i alpha_i beta_i) * product_j u_j.

Commuting with F makes all alpha_i equal, and all beta_i equal. If s is even, this scalar sum is zero in characteristic two.

But the pure x projection of N is the nonzero norm sum of the x-axis additive group, i.e. a nonzero top augmentation monomial. Contradiction. The argument applies equally to Phi(N)=Q by taking inverses. Even if Q is scaled by a nonzero scalar, its projection after an equivariant automorphism still vanishes. Therefore for every even s>=4 there is NO Gamma-equivariant algebra automorphism realizing the usual quadratic Morse normal form. In fact there is an unavoidable pure degree-s register that cannot be removed by a Frobenius-cyclic coordinate correction; the obstruction is exactly the parity of the number of conjugate axes.

This is at the level of multiplicative algebra-coordinate changes, not a proof that linear endomorphisms or image modules fail to be equivariantly conjugate. The homology theorem above is fully compatible with this obstruction because it works with filtration, not coordinate conjugacy.

## 4. Finite image checks (not a module-isomorphism proof for even s)

Direct F_2 elimination of hyperbola columns and (F^t-I)^j on their image, with t the odd part of s:
- q=8: im rank28, odd-degree case.
- q=16: ranks 120,86,54,27,0 for powers j=0..4, matching unordered-pair permutation orbits (2 of size1, 5 of size2, 27 of size4).
- q=32: im rank496, odd-degree case.
- q=64: ranks 2016,980,0 under F^3-I, matching 56 size1 and 980 size2 unordered-pair orbits.

These confirm the peer half-turn ranks and additionally the intermediate q16 powers. They constrain the even-degree image problem, but restriction to a cyclic subgroup alone does not certify the complete Gamma-module. The associated-graded homology proof and the algebra obstruction are independent of these tests.

## Archive crosswalk

- [Golden geodesic recursive marked refinement split](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/research/littlewood-golden-geodesic-recursive-marked-refinement-split.md): odd-step averaging permits an equivariant local retraction, while the even seam has a fixed midpoint and parity obstruction. Here the pure top monomial, not a geometric midpoint, is the fixed contribution whose equivariant correction vanishes.
- [October tournament deletion/Hasse Frobenius exact p-complex](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/05-knowledge/results/tournament_hasse_frobenius_20261019/PADDING_FROBENIUS_PROOF.md): filtration and characteristic-p nilpotence distinguish exact homology from concrete generators. Our degree-s concentration supplies the exact named semilinear point module even without a coordinate gauge.
- [November H17 relative lifting history](https://github.com/eliottcassidy2000/math/blob/47266ef8e672d07f73a8535ab6bd61069b63c286/05-knowledge/results/h17_exact_repairs_20261112/history/HISTORY.md): equality of associated dimensions is much weaker than preserving the next transition. Here the natural filtration *does* recover the homology module because its support is one degree, whereas it cannot simply remove the mixed-degree extension in the image.
- Peer odd-degree Frobenius closure uses averaging and identifies the tournament-arc image. We obtain the point homology without averaging and prove why that same equivariant algebra route cannot extend through even degree. A different linear construction for the remaining image problem is still possible.

No new proof of absolute shtuka, RH, or a global Erdős conjecture is claimed.
