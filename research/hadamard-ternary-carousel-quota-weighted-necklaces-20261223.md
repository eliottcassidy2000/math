# The missing ternary quota: exact phase change and weighted necklace law (pass 119)

Directory 000058: operational technology content excluded; independent tournament theory. We finish the m=3 exception to [pass118](https://github.com/eliottcassidy2000/math/commit/6cd940e97225511bac9d7df4443becf48c13a8b8). Each odd carousel is the cyclic-order tournament; rotations act independently in the recursive children and at the root. We count rotation/wreath orbits, not labeled masks. Radius 1 means trivial stabilizer.

## Entire weight polynomial
Let W(x) be the generating polynomial for rigid child types, with weight equal to number of ones. For odd outer size q,

    W_new(x) = (1/q) sum_{d|q} mu(d) W(x^d)^(q/d).

Indeed every child must be rigid, then the ordered necklace of types must have primitive period q. Counting words of period dividing q/d multiplies each child weight d times; Möbius inversion isolates primitive words, each of which has orbit q. This gives exact composite-order recursion without an independence assumption.

For the innermost three-cycle W=x+x^2. For q=3 the operator maps x^w+x^(w+1) to x^(3w+1)+x^(3w+2). Therefore through any pure ternary prefix with N=3^h leaves there are exactly two rigid orbits, of weights (N-1)/2 and (N+1)/2. It is impossible to maintain the naive N/3 quota after the first outer layer.

At the first outer order q>=5, applied to the pure ternary prefix, write u=(N-1)/2. Minimum weight becomes qu+1, unique: a necklace with one heavier child. The next weight qu+2 has precisely (q-1)/2 types, the possible cyclic distances between the two heavier children. Both words are primitive because their minority sizes 1 or 2 are coprime to odd q. Thus the q=3 exception is literally a two-type freeze breaking at q>=5.

At the next outer order t (if present), minimum weight is t(qu+1)+1, with (q-1)/2 minimum types. A one-heavy-child necklace attains this, and the only all-minimum necklace is nonprimitive. Since now there are at least two minimum-weight types, all remaining outer orders multiply minimum weight by their order, with no added weight tax. Moreover the number of minimum types thereafter evolves exactly by the primitive necklace count P_q(a)=sum_{d|q}mu(d)a^(q/d)/q, which always has at least two types for odd q>=3, a>=2.

This is an all-order exact formula for an arbitrary outer sequence, including when the first nonternary order is composite. No asymptotic or search needed.

## Low-degree readout
For general W=x^w A(x), write A=a+b x+c x²+... . If p is the smallest prime factor of q, then for 1<=j<p, [x^(qw+j)] W_new=[x^j]A(x)^q/q. This follows because every proper periodic contribution has weight increment divisible by d>=p. In particular the first two coefficients above qw are b a^(q-1) and c a^(q-1)+(q-1)b² a^(q-2)/2. So the same one-/two-site law operates for every odd q. When a=1 and b=1, the second coefficient increases by (q-1)/2; at ternary frozen inputs c=0 this is exactly the first split.

When a>=2, minimum-type count follows P_q(a), and the next weight multiplicity is b a^(q-1). This isolates the first two weight layers without computing any larger coefficients; it is a structural recursion on counted types, not merely a census.

## Cross-links
- [Cyclic ternary modules versus coupled tournament orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-ternary-nodes-versus-coupled-tournament-orbits.md): independent cyclic modules give the exact tree action.
- [Affine swap primitive lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-swap-cubes-primitive-lifts-and-one-extra-ternary-digit.md): the first additional digit occurs only where periodicity must break.
- [Cantor balanced ternary clusters](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cantor-balanced-ternary-cluster-thresholds.md): a new cluster of two marks, rather than single mark, changes multiplicity.

Shannon's rank-r pair-bucket result distinguishes repeated from new labels. Here the first two overweight labels are exactly the different cyclic pair distances; they create permanent new minimum types one level later. Gauss's carousel H1 topology transfer has a different (vertex, homology) price; this theorem measures weight and orbit rigidity only.
