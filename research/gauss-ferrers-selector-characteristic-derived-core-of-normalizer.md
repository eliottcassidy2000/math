# The Ferrers counter is the derived p-core of its normalizer

[Shannon's selector](https://github.com/eliottcassidy2000/math/blob/bfed936f86c3c184e0419b01b8e1a8ba8975a216/research/shannon-automorphism-subgroup-ferrers-universal-counter-tower.md) realizes three counter moves as actual square-zero subgroups in GL_r(F_p). It needs a conjugacy-class choice. Here is an exact partial internalization: each non-full board is recovered as a characteristic subgroup of its normalizer, and the whole normalizer is a natural linear image of the ordinary automorphism group of a four-exponent abelian p-group.

Let V have dimension r, L⊂A have dimensions 1,2, and choose a proper intermediate B containing A of dimension r−k, where 0<k<r−2. Define
```
U = {1+u : u(V)⊂A, u(A)=0, u(B)⊂L}.
```
Its rank is r−2+k. The exact normalizer is P=Stab(L⊂A⊂B), and
```
U = [O_p(P), O_p(P)] .
```
In particular a uniform characteristic read implements each of k=1,2,3 on this family once the flag is in the input group; all three lie in non-full boards starting at r=6. At the square-zero threshold r=5, k=3 fills the board. Then P is Stab(A) and U=O_p(P), not its derived group. Both cases can be combined by taking the last nontrivial lower central term only if the desired board is the top-right block; **that is not this board**. The uniform operation here really is the *second* lower central term for four nonempty blocks.

## Recover the marks, then the group

The sum of the images of u and the common kernel of u are both A (the first row allows every functional on V/A, and k>0 allows a second independent image). For v∈V, let E(v) be the linear span of all u(v). It is 0 on A, L on B\A, and A on V\B: outside B the allowed second row can evaluate arbitrarily, independently of the first. Thus B is where the evaluation rank is at most one, and L is its single nonzero evaluation line. Any normalizer must preserve this flag, and conversely preserving it preserves U.

In block order (L,A/L,B/A,V/B) the p-core R=O_p(P) is the strictly upper unitriangular block group. Indeed the diagonal quotient is a direct product of general linear groups, each with trivial normal p-core by the fixed-vector argument. Its derived subgroup comprises exactly the off-diagonal blocks of gap at least two. The first superdiagonal quotient is additive, giving one inclusion. For the other inclusion, each elementary entry across a gap of at least two is the commutator of two entries through any intervening nonempty block. These generators fill the three blocks (1,3),(1,4),(2,4), which are exactly U. For the full board the same argument on the two-block parabolic proves the exceptional formula.

The parabolic P is self-normalizing. Its invariant subspaces are exactly the members of the full indicated partial flag, plus zero and V: take a vector in the highest occupied block of an invariant subspace, use upper elementary matrices to obtain every lower block, and the diagonal general linear group to span that highest block modulo the lower ones. Different flag dimensions cannot be permuted by a linear map. So the normalizer iteration of U makes one jump to P and then stops, rather than implementing a further counter tick.

## Encode the flag without a named vector-space frame

Write d=(1,1,r−k−2,k) and form the abelian odd-p group
```
J = (C_p)^(d_1) × (C_(p²))^(d_2) × (C_(p³))^(d_3) × (C_(p⁴))^(d_4).
```
In J/pJ the intrinsic filtration consists of the images of J[p^i], i=1,2,3. They have the desired dimensions; automorphisms of J preserve them. In the chosen primary blocks, reduction of a map from exponent p^j down to p^i with i≤j is arbitrary, while maps in the opposite direction reduce to zero. Any upper block-triangular matrix with invertible diagonal blocks therefore lifts to an endomorphism of J. Since it is invertible mod p it is an automorphism: if J=im(g)+pJ, the finite cokernel C satisfies C=pC and vanishes. So the image of the natural Aut(J) action on J/pJ is all of P. The characteristic read in P now recovers U without specifying a basis or conjugate among those preserving the encoded flag.

This is a finite explicit **two-stage description and readout**, not a step of whole Aut iteration. The quotient image uses the underlying input J, and the next four-exponent register is not regenerated automatically. One precise follow-up is to recognize the kernel of the reduction action from the abstract group Aut(J) alone, or replace it by a characteristic layer with the same counter response. After that one still needs a genuine zero test and a way to replace the four multiplicities at the next rung.

Archive dictionary: the [independent Recamán history test](https://github.com/eliottcassidy2000/math/blob/3a54c839392cb7d4f65e181d42730e43018dede3/research/gauss-recaman-tower-history-rate-switching-banks-and-abelian-returns.md) separates a retained flag from the rule that queries it; the [joint tournament move squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) separate compatible actions from their scalar outputs; the [four affine center ports](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) say what an actual successor can read at its center rather than an externally selected subgroup.
