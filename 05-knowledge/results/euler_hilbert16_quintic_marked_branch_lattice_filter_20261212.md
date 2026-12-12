# A marked branch-lattice filter for the real quintic component problem

The [Conjectures.io target](https://conjectures.io/problems/hilbertcatalog-hilbert16quinticsurfaces-conjecture) asks to rule out 24 or 25 real components for a nonsingular complex quintic defined over R. The [classical constraints and known types](https://arxiv.org/abs/math/0004134) give 23 as achievable and at most 25. The useful transfer from marked integral gluing is to keep each real component's branch class, not only the quotient signature. The statements here are necessary tests on any putative counterexample, not nonexistence.

Let X be the complex surface, F its real part, Y=X/conjugation, B the branch surface in Y, c=b_0(F), and b=b_1(F;F2). Smooth Y by using the local normal coordinate z squared in an invariant normal disk bundle. The quotient is simply connected: X is simply connected by Lefschetz; any loop in Y can be based at a branch point, arranged to avoid B on its interior, and lifted to a loop in X starting and ending at the unique preimage of the basepoint. The projected contraction then works downstairs. The familiar double-cover signature formula and J on the real normal bundle give
```
e(Y)=(55+chi(F))/2,   sign(Y)=(-35−chi(F))/2.
```
Here F has self-intersection −chi(F) in X (the J-isomorphism reverses the appropriate normal orientation); the normal Euler number of its downstairs branch copy is −2chi(F). These identities use the usual local orientation of the branched quotient. See the [real surface quotient and signature framework](https://arxiv.org/abs/math/0004134).

## Exactly one relation among the branch components

Over F2, compatible triangulations of a branched double cover give a short exact chain sequence
```
0 -> C_*(Y,B) -> C_*(X) -> C_*(Y) -> 0,
```
where the first map adds the two lifts of each nonbranch cell and the second projects. A branch cell is sent identically by the projection and occurs twice, hence cancels, in the lift sum. Since H_1(X)=0, H_3(Y)=0, and H_1(Y,B)=F2^(c−1), the homology sequence shows
```
dim H_2(Y,B)=53−b_2(Y)+c−1.
```
The pair (Y,B), with H_1(Y)=0, then gives the rank of the component classes in H_2(Y;F2) as 2b_2(Y)+b−53−c+1=c−1, using chi(F)=2c−b. Their one relation is the full sum zero: B is the branch locus of a double cover, so its total mod-two class vanishes. Equivalently, the complement-cover class evaluates to one on every normal meridian and the Thom exact sequence forces the total class to vanish.

The resulting dimension-(c−1) subspace L is isotropic for intersection mod 2. Distinct components are disjoint, and their normal Euler numbers downstairs are even. The code L loses no component marks except simultaneous complementation.

## The component-count cases and a characteristic mark

There is exactly one nonorientable component of F. Every nonorientable embedded component of the orientable RP^3 is one-sided and represents the nonzero mod-two surface class. Two such components would intersect mod two by the RP^3 cup product; the odd degree guarantees their union has nonzero class. Its nonorientable genus is odd, since w_1(F)=x restricted from the hyperplane class x of RP^3 and <x²,[F]>=<x³,[RP^3]>=1. Thus b is odd.

Smith gives 2c+b<=55, and the real Euler bound gives 2c−b<=45 (the complex h^(1,1)=45). If c=25 then b=5. If c=24 then b is 3,5,7 initially, but b=7 would be maximal and its Euler characteristic 41 would violate the maximal Rokhlin congruence modulo 16 with signature −35. Thus the possibilities are
```
(c,b)=(25,5) or (24,3):  b2(Y)=48, signature −40;
(c,b)=(24,5):            b2(Y)=47, signature −39.
```
In particular the first two cases share the same unmarked quotient numerical data; their branch span dimensions are 24 and 23, respectively.

For c=25 the isotropic branch span is maximal in the nonsingular mod-two pairing. Its orthogonal complement equals itself, so it contains the characteristic vector w_2(Y), since that vector pairs to zero with every isotropic vector. It is nonzero: a spin smooth Y would have signature divisible by 16, unlike −40. There is consequently a unique nonempty subset of the orientable branch components representing PD(w_2(Y)), since the only relation is the full sum and we can uniquely choose the representative excluding the one nonorientable component.

For the putative type with 24 spheres and one nonorientable genus-five component, write k for the number of spheres in that characteristic subset. Each downstairs sphere has square −4, and all are orthogonal. Tubing the marked spheres together along disjoint paths gives a characteristic sphere with square −4k (the same integral sum); equivalently use the disjoint characteristic surface whose quadratic first-homology readout vanishes. The [characteristic-surface Rokhlin congruence](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/guilloumarinrohlin.pdf) now gives −40≡−4k mod 16. Thus
```
k in {2,6,10,14,18,22}.
```
This is a concrete marked test: in searching patchworked counterexamples of this type, track the sphere classes in the quotient, solve the binary characteristic-vector equation with the nonorientable mark fixed to zero, and reject a wrong charge. Ordinary Euler and signature tests alone do not attach a characteristic bit to a *specific* component; this is the precise relation to the earlier four-dimensional gluing and integral comparison work. It does not establish that these admissible marked charges cannot occur algebraically.
