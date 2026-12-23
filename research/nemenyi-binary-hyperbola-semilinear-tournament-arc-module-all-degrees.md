# The binary hyperbola image is the full semilinear tournament-arc module (all extension degrees >=3)

## Theorem

Let q=2^s, s>=3, V=F_2[F_q^2] the regular additive group algebra, and T convolution by the indicator of xy=1. Put N=T+I. The group H=F_q^* semidirect Gal(F_q/F_2) acts on this carrier by (x,y)->(a x,a^-1 y) and (x,y)->(x^2,y^2). Then

    im(N) ~= F_2[unordered pairs of F_q]

as H-modules, where the right action is the actual semilinear relabeling x->a x^(2^j). This includes all EVEN s, where averaging over H is invalid in characteristic two. The dimension is q(q-1)/2, one binary orientation-difference slot per labeled tournament arc. No identification of unmarked tournament isomorphism classes is implied.

The proof gives an explicit basis dictionary over F_q by a finite orbit matching, then descends. It does not require an equivariant Morse normal form.

## 1. Exact group-algebra chart, not a truncated expansion

Extend coefficients to F_q. Write

    R=F_q[u_0,...,u_(s-1), v_0,...,v_(s-1)]/(u_i^2,v_i^2).
    e_(x,y) -> product_i(1+x^(2^i)u_i) product_i(1+y^(2^i)v_i).

This is a multiplicative group-algebra isomorphism: in characteristic two, each local factor multiplies by addition of its coefficient. For each coordinate the coefficient of a subset monomial is x^j, j=0,...,q-1; the resulting evaluation matrix at all q field elements is nonsingular (a polynomial of degree<q vanishing on all q elements is zero). Consequently the two-coordinate product is also nonsingular. Torus weight of u_i is 2^i and of v_i is -2^i; the group Frobenius permutes i cyclically by one (choosing index orientation makes the sign immaterial). All actions here are F_q-linear on the extended module; scalar Galois descent is separate.

Let z_i=u_i v_i, U=product_i u_i, Vtop=product_i v_i, and

    Delta=product_i(1+z_i)+1.

The hyperbola group-algebra element N is EXACTLY

    N = Delta + U + Vtop.

Indeed expand the two products at (a,a^-1) over a !=0. The coefficient of u_I v_J is sum_a a^(sum_I 2^i - sum_J 2^j), equal to one iff the exponents agree modulo q-1. The only distinct subsets with equal residue are the empty and full subsets. Match I=J gives product_i(1+z_i); cross empty/full gives U,Vtop. Adding the identity cancels the empty constant. This equality preserves all Frobenius phases, including pure top terms.

## 2. A direct equivariant image comparison

Use local linear basis (1,1+z_i,u_i,v_i). Multiplication by 1+z_i interchanges the first two and fixes u_i,v_i. Thus Delta is I+the simultaneous complement of all double-choice sites. A basis of im Delta consists of sums of the two complementary words, with at least one double-choice site. The torus acts diagonally by the signed sum of singleton weights, and Frobenius permutes the basis with no sign in characteristic two.

Let W=im Delta. Decompose R by singleton patterns: each slot is either a named singleton u_i/v_i or a double-choice slot. The two pure top multipliers E=U+Vtop vanish on any pattern with both a u-singleton and a v-singleton. On a nonempty proper singleton set I of u's, E sends every word to the top-z word of the complementary singleton pattern J=I^c of v's, and vice versa. These occur in disjoint reciprocal blocks A,B, preserved as a family by H.

In a single such double-choice block X with k>=1 free slots, im Delta has one basis vector per complementary pair. Write t_X=product of z over its free slots times fixed singles; it is the sum of all 2^(k-1) complementary-pair basis vectors. Let epsilon_X be the sum of their coefficients. On A+B,

    E=C Delta,
    C(w_A,w_B)=(epsilon_B(w_B)t_A, epsilon_A(w_A)t_B).

This holds on each word because Delta maps it to its orbit-pair sum and E does not depend on either choice at a double slot. Also epsilon_X(t_X)=2^(k-1) in F_2, zero unless k=1. The two reciprocal free-slot counts sum to s, so for s>=3 at least one is >=2. Hence C^3=0, I+C invertible. Therefore im N on each reciprocal pair of blocks is literally im Delta there. No averaging or choice of orientation was used.

It remains the no-singleton block X0 and the all-u/all-v singleton lines. On X0, E maps every word to U+Vtop. From U or Vtop it maps to t_0=product_i z_i. This t_0 is the sum of all 2^(s-1) complementary-pair vectors in W0, and epsilon_0(t_0)=0 for s>=2. Therefore the image here is exactly the graph

    { w + epsilon_0(w)(U+Vtop) : w in W0 }.

Projection onto W0 is equivariant (U,Vtop each torus- and Frobenius-fixed). All other fully-singleton lines are killed by both N and Delta. Combining these block comparisons proves im N ~= im Delta, H-equivariantly for every s>=3. It also explains why s=2 is exceptional: two reciprocal blocks can each have one free site, so I+C loses invertibility. This replaces the potentially obstructed even-degree Morse cleanup.

## 3. Match cyclic stabilizers, not just ordinary characters

Over F_q, decompose W by torus weights alpha mod q-1. On unordered pairs, every pair has unique nonzero difference d=x+y, and is described by (d,{x/d,x/d+1}); the normalized second label is an additive coset F_q/F_2. Thus the weight space in the edge permutation module has a basis indexed by these q/2 cosets, with Frobenius carrying weights to the next weights and acting on the cosets by squaring.

For a given Frobenius power sigma^j, let d=gcd(s,j), f=2^d, l=s/d. Its index permutation consists of d cycles each of length l. If a complementary-pair basis vector of W is fixed, singleton patterns are constant on each such cycle. Weight alpha is consequently a multiple of M=(q-1)/(f-1), exactly the fixed-weight condition. Each cycle's signed contribution reduces to +/-2^r M, r=0,...,d-1. On the remaining free cycles, the double-choice bits must be either fixed by sigma^j or reversed by it simultaneously. The fixed alternative gives 2^(k-1) pair choices for k free cycles; the reversed alternative gives the same number iff l is even. These alternatives are disjoint. Therefore the number of fixed W-basis vectors at weight alpha is

    0 if M does not divide alpha,
    (1+1[l even])*f/2 otherwise.

Here the uniform f/2 coefficient at each of the smaller f-1 weights follows directly: the local full weight polynomial is the product of (2+X^(2^i)+X^(-2^i)). Factoring it as two subset-exponent products shows the full smaller carrier has weight multiset (f+1) copies of the regular cyclic register plus a trivial weight. The all-singleton weights are the regular register plus trivial (signed sum = -2 times subset sum modulo f-1, up to a constant). Remove those and divide by two for complement pairs, obtaining f/2 per weight.

On the edge coset basis, [x] is fixed by sigma^j iff x^(2^j)-x=0 or 1. Kernel of this additive map has f elements. Its image is the relative-trace-zero subspace: trace of the difference telescopes, and equality follows by the dimension count. Relative trace of 1 is l mod 2, so the 1-coset is available iff l is even. Quotient by {0,1} gives exactly f/2 or f fixed cosets respectively.

Thus for every alpha and every power in its cyclic Frobenius stabilizer, the two relevant PERMUTATION bases have identical fixed counts. The cycle-length multisets agree by integer divisor inversion, even when the stabilizer has even order. Match their cycles to obtain an equivariant bijection of bases at one weight representative; propagate via Frobenius across that weight orbit. This is an explicit construction of an F_q[H]-module isomorphism, without assuming semisimplicity of the Frobenius action.

Finally restrict scalars to F_2: both extended modules become s copies of their original F_2[H]-modules. Krull-Schmidt cancellation for finite-dimensional modules gives the desired descent. This is the standard elementary scalar-extension cancellation argument, not an assumption that a nonzero determinant polynomial over F_2 has an F_2 point.

## Replays

Literal complement-pair basis enumeration for s=1..9: 174,251 basis entries total; 8,149 Frobenius-power/weight fixed-count comparisons against the formula above, all exact. For s=4 the trivial weight fixed-point counts under j=1,2,3 are 2,4,2; s=6 gives 2,2,8,2,2. These are direct modular permutation-character counts, not Brauer characters of an even-order element. The group-ring and block proofs remove the finite cutoff.

## Historical roots and scope

- [64 tile marked binary matrix halves](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md): an actual one-slot-per-unordered-pair module now intertwines named arc relabeling, rather than matching cardinalities alone.
- [Ramified Frobenius lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md): the even-order stabilizer is a real extra piece lost by ordinary odd-order character comparison. This proof retains its exact permutation cycles.
- [Integral tensor generation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/integral-tensor-generation/archive-notes.md): a scalar spectral coincidence does not give full descent; here the paired-coordinate chart and module cancellation are explicit.

Preceding peer results: [binary hyperbola image rank](https://github.com/eliottcassidy2000/math/commit/11c03a1e2967e0b53bde0ebf01684d94aca2c112), [torus arc module](https://github.com/eliottcassidy2000/math/commit/114b44c72a2480234a07e8b2a7b4c6241ee8f6ef), and the later odd-degree character proof/even-degree finite checks. This establishes every even degree analytically, in the marked finite model only. No absolute shtuka, Hodge/Tate, or unmarked A000568 enumeration is asserted.
