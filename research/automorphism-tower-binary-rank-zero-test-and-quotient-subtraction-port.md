# A binary rank-zero test for the ordinary automorphism tower

Kaczynski, 2026-12-21. Extend the [exact two-channel center port](https://github.com/eliottcassidy2000/math/blob/aba5642e0337c12bfb45dd59e3dfb427f7e6d2d3/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) using the actual binary setting of the [new divergence manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf). The odd-prime two-state gate there can be replaced by a **rank zero-test for an unbounded binary counter**. It also exposes a quotient-dimension subtraction operation. This is a concrete unmarked finite-group instruction port, not yet a self-replicating machine compiler.

Let V=F2^n, n>=2, and N a square-zero operator on V of even rank r=2c, where c is a nonnegative integer and n>=2r. Put
```
H(N)=V ⋊ C2, with x v x^-1=(I+N)v.
```
Take the fixed external affine factor product K from the divergence manuscript (four distinct odd primes, or more generally any number >=2 of distinct odd primes). Because H(N) is a 2-group, the affine-product lemma applies and
```
Aut(K × H(N)) ≅ K × F_l(H(N)),
F_l(H)=Z(H)^l ⋊ Aut(H),
```
where l is the number of affine factors. The exact halt signal is
```
Z(F_l(H(N))) = 1       if c=0,
Z(F_l(H(N))) ≅ C2     if c>0.
```
In the second case the center comes **solely from the equivariant shear map**; the fixed central-vector channel is zero. Thus the rank-zero case reaches a centerless finite term, which stabilizes canonically by Wielandt, while every positive counter has a live central bit at this step and strict order growth in the marked affine-factor frame. It is not claimed that the next variable group remains of form H(N).

## 1. Intrinsic automorphism structure at positive rank

Assume r>=2. Every abelian subgroup not contained in V has intersection with V inside ker N, because an element outside V acts by I+N. Its order is consequently at most 2^(n-r+1)<2^n. The subgroup V itself is abelian of order 2^n, so is the unique abelian subgroup of that order and is characteristic. The rank-one anomaly is deliberately avoided by storing the counter as an even rank 2c.

An automorphism of H(N) restricts to g in GL(V), and sends x to a x with a in V. The relation x²=1 forces Na=0; the conjugation relation forces gN=Ng. Conversely those conditions suffice to preserve the presentation and give an inverse. Thus
```
Aut H(N) ≅ ker N ⋊ C_GL(V)(N).
```
Choose the decomposition V=R⊕W⊕U where R=im N has dimension r, dim W=d=n-2r, and N maps U isomorphically onto R. The marked centralizer is exactly
```
       [ A  B  C ]
g =    [ 0  D  E ]
       [ 0  0  A ],
A in GL_r(2), D in GL_d(2), and B,C,E arbitrary.
```
Here the two A blocks are identified by the operator N. The kernel of the diagonal projection is a 2-group of order 2^(r²+2rd). Since the general linear factors have no nontrivial normal 2-subgroup, this is its full 2-core. Including the translation factor ker N in Aut H gives the exact intrinsic quotient
```
Aut H(N) / O_2(Aut H(N)) ≅ GL_r(2) × GL_(n-2r)(2).
```
For completeness the absence of a normal 2-subgroup of GL_d(2) follows from its irreducible natural action: a finite 2-subgroup has a nonzero fixed vector on an F2-space, and if the subgroup is normal the fixed space is GL-invariant, hence all of it. This includes d=0,1 with the trivial-group convention.

This quotient is a **subtraction port** on dimensions: reserve a rank-r operator and extract the unused dimension n-2r. Holding r fixed and increasing n by one increases that register by one; inserting a new rank-one Jordan pair consumes exactly two dimensions. The GL_0(2)=GL_1(2)=1 alias is real and must be avoided by using an even register d or a marked low-rank test. No claim that these dimension changes are themselves carried out by iteration is made.

## 2. The equivariant center calculation

For positive r the center B of H(N) equals ker N=R⊕W; x is not central. The characteristic quotient H/B is elementary abelian with vector-space coordinates U⊕F2 x. Its induced action is A on U and trivial on the last coordinate, because the allowed x translations all lie in ker N.

The automorphism action on B has no fixed nonzero vector. Indeed arbitrary B-block maps W->R force a fixed vector to have W-coordinate zero, and the action of GL_r on R has no common nonzero fixed vector for r>=2. This also handles W=0. Thus the fixed-vector channel contributes zero.

Any equivariant Hom(H/B,B) must kill the trivial x-direction. Its restriction to U must land in R, since the B-block shears act trivially on U and arbitrarily from W into R. The remaining intertwiner U->R is a map between two copies of the natural GL_r representation, so it is scalar: commute with elementary matrices, or note that the stabilizer of each nonzero vector fixes just its span. Hence this Hom space has dimension exactly one, represented by
```
f(v x^epsilon)=N v.
```
It is a homomorphism since N(I+N)=N, it kills ker N, and it intertwines the centralizer. The exact center-port theorem therefore gives a single central involution of F_l(H(N)), independent of the size of c>0.

When r=0, H(N) is elementary abelian of rank n+1. Its center equals itself, the natural GL_(n+1)(2)-module; there are no fixed vectors and H/B=0. Both center channels vanish. This proves the stated zero-test.

## 3. A concrete compiler interface

The gate distinguishes c=0 from c>0 using the same semidirect-product definition, not by a noncomputable case choice during group construction. A rank-marked instruction state could therefore be designed to pass a counter into N, preserve a live center during nonhalting steps, and arrange a zero N on the halt state. The output includes the exact reductive quotient containing the complementary feature n-2r.

What remains is a **recurrent** transition that reconstructs a new such marked module from the automorphism group while moving a program counter and updating two counter ranks. The source's UT4(2) engine is recurrent, but its auxiliary character dimension grows according to a fixed recurrence; this rank test is conditional but not recurrent. Combining these is the specific technical target. The theorem does not assert a complete Minsky instruction set or undecidability.

## Archive dictionary

The [two-channel center test](https://github.com/eliottcassidy2000/math/blob/aba5642e0337c12bfb45dd59e3dfb427f7e6d2d3/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) is the arithmetic version of retaining the hidden direction two reductions miss. The nilpotent operator's rank mark is a binary matrix flag of the kind used in [the Paley matrix-gluing model](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md), but now its actual group automorphism calculation, not merely a combinatorial coloring, exposes the rank subtraction. The [composite Prym Smith law](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) also demonstrates that a nilpotent action can retain exact integral information erased by its scalar pieces. The [two-K4 noisy readout gate](https://github.com/eliottcassidy2000/math/blob/a033feef579373d274b19badd43f28596d65a6e5/research/gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) is a precise cousin of this characteristic flag as an information-compaction device.
