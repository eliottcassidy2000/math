# Two countable Frobenius registers each extend, but not together

This combines [Euler's finite-bit extension](https://github.com/eliottcassidy2000/math/blob/2b00c1b557f76cc5f575a9274f41abfa7cc66f91/research/euler-hidden-frobenius-characters-invariant-measure-extension.md) with [Kaczynski's graph criterion and failure example](https://github.com/eliottcassidy2000/math/blob/4bb5d9861cf5ae3a202c99df613eab1aa4d8bedb/research/countable-hidden-frobenius-graph-extension-dichotomy.md).

Let X=Y=F₂^N with the product Haar laws, D the finite-support subgroup of X, and V=X/D. There are two algebraic isomorphisms F,G:V→Y with these properties:

1. The lifted graph of each register has full product outer measure. Each individually has the unique invariant countably additive extension, and each full report fiber is a countable coset of D.
2. Every finite combined bank of bits from the two registers has the fair, independent extension over the original tape.
3. There is no countably additive measure that extends all those finite joint laws on the sigma-algebra of the **two** full registers. In particular the two individual invariant extensions do not have a common invariant extension.

## Construction

Fix the bad surjection H:V→Y from Kaczynski's even-lane construction. Its lifted graph is outer-null. Construct F by transfinite linear extension, always putting G=F+H on the same subspace. Require both F and G to remain injective. If the current domain is U and v is outside U, the two forbidden sets for F(v) are im F|U and H(v)+im G|U. Both have cardinal less than the continuum at every stage. Use a recursion of length continuum, interleaving these tasks:

* Meet every positive product compact set with the lifted graph of F, and separately of G. Fubini gives continuum many possible x with positive vertical sections; a small subspace U excludes fewer than continuum many x because D is countable. The vertical section at a remaining x contains continuum many y. Whichever register is prescribed by membership of (x,y) in the compact set, the two small forbidden sets leave a choice.
* Extend to every v∈V. For this, any y outside the two forbidden sets works.
* Put any prescribed y not already in the image into each register's image. For F, choose v outside U such that H(v) lies outside y+im G|U, and set F(v)=y. This is possible since H is onto: exclude also H(U), still a small set. For G swap roles and set F(v)=y+H(v).
* Realize all finite joint report patterns. Pick finite sets of coordinates from both outputs and prescribe bits. The overlapping coordinates prescribe just the corresponding finite coordinates of H(v), with value equal to the sum of the two given bits. The solution set in V is a coset of a finite-index subgroup, hence has continuum many elements, so pick v outside U. The remaining conditions on F(v) specify only finitely many bits, with continuum many choices, allowing avoidance of the forbidden sets.

At a stage indexed below the initial ordinal of the continuum, the available small-subspace argument also works for singular continuum: the current span has cardinal at most the maximum of the stage cardinal and ℵ₀. All conditions are therefore satisfied without a continuum-hypothesis assumption.

## Why no joining law exists

Property 1 follows from meeting all positive compact sets and the graph criterion. For property 2, each finite report list is algebraically independent (the joint finite image is onto), and each character kills D, so Euler's finite theorem applies to the combined list. If a countably additive measure agreed with these laws, push it forward by the old tape and by F and G. Cylinder uniqueness gives the joint product Haar law; for the old tape and F+G=H this forces product Haar too. But their actual graph lies in the Borel null event that the report agrees with the old even lane eventually. The preimage of that event is the whole carrier, a contradiction.

This is sharper than one bad bank with consistent finite laws: neither individual countable bank is bad, and both can separately recover the input modulo finite support. Failure lives only in their cross-register seam. No assertion is made about the original countable tower being able to observe these nonmeasurable algebraic characters.
