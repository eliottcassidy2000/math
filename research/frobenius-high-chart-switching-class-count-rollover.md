# The dyadic rollover changes orientation multiplicity, not just support

In the [Frobenius partial tournament](https://github.com/eliottcassidy2000/math/blob/c5253ecc4ff9ed34659edfecd79a88234a6f34cb/research/gauss-frobenius-coset-optimal-partial-tournament-switching.md), put V=F₂[t]/(t^n), J=1+t. Retain Euler's [high-support regime](https://github.com/eliottcassidy2000/math/blob/811eb47ca53d1beb492b1b788db586023643bee0/research/euler-frobenius-pure-chart-second-optimum.md): n≥7 and |S|>5·2^(n−3). A support S is then a union of J-orbits in V minus t²V. Let o(S) be the number of included direction orbits. For a fixed such S the exact number of orientations modulo **vertex switching alone, at fixed marked addresses**, is
```
2^(o(S)−1) if n or n−1 is a power of two,
2^o(S)     otherwise.
```
The factor of two is an independent lift class, not a relabeling or a second choice of support. The next paragraph gives the more precise test for any spanning J-invariant subset of the canonical support and any chart having the canonical square form.

## From the orientation to a unique signed lift

With a connected support, the kernel of the signed permutation action over the identity is the scalar sign. Write E for the resulting marked extension of the translations by {±1}. The quadratic square form determines the extension: the sign squares of lifts of a basis and all their pairwise commutators give a presentation by collecting toward that basis. In the high band this is the pullback of Q8 from V/t²V. The extension is marked setwise over V, but its identification with a fixed copy has ambiguity precisely V* (multiplying lifts by any F₂-linear sign character).

The signed extension acts regularly on signed vertices: for each x there are exactly two lifts carrying the positive root to the two signed copies of x. Thus a chosen section s(x) marks positive copies of all vertices; changing s is exactly vertex switching. A translation-invariant orientation is consequently given by an odd function f:E→{0,±1}, nonzero exactly over S, via f(s(x)^−1s(y)). Conversely every orientation yields such an f after choosing its signed root and identifying E. Skewness is automatic since e^−1=−e on S. A signed lift of J fixing the positive root is unique (the only remaining ambiguity is the scalar). Its action is precisely a lift ρ of J to E; preserving the orientation says f∘ρ=f. Conversely such a ρ and f construct the required signed permutation. Two pairs (ρ,f) at the same fixed addresses are therefore equivalent exactly by the automorphism characters of E over V. No quotient by relabeling is being taken.

## The one character obstruction

Start with Gauss's quaternion lift ρ₀ of J. Every lift is ρ₀ twisted by a character ψ∈V*. Conjugating by a character changes ψ by an element of the image of (J−1)*, which consists precisely of the characters vanishing on v=t^(n−1). Hence there are two candidate conjugacy classes, distinguished by ψ(v).

For a direction a of valuation i with orbit length L=2^ceil(log₂(n−i)), the total extra sign after the orbit is the evaluation of ψ on
```
a + Ja + ... + J^(L−1)a = t^(L−1)a.
```
The identity follows from (X^L−1)/(X−1)=(X−1)^(L−1) in characteristic two. The vector on the right is zero unless n−i=L, in which case it is exactly v. The base lift ρ₀ has no backward sign on any canonical active orbit. Thus the nontrivial twist is admissible iff no included valuation i has n−i a power of two. In the high band S contains some directions of both valuations because removing either whole layer would move below the band. This yields the stated n,n−1 rollover.

For each admissible lift, choose either sign independently on each active orbit, giving 2^o(S) functions. Its residual automorphism group is the two J-fixed characters, with the nontrivial one reading the constant coefficient on V. It acts freely because a spanning S meets valuation zero. Divide by 2 for each admissible twist. If global converse is also quotiented out on these pure charts (without admitting additional charts), divide by a further 2: sign reversal on every orbit cannot agree with the residual character, which leaves valuation one alone.

In particular the orbit-deletion support census now has a separate orientation multiplicity. At a rollover one character disappears because a named full circuit hits the deepest bit; between rollovers both lifts coexist. This is the Mac Lane coherence-versus-cost distinction in a finite cyclic computation, the Ferrers marked-carry distinction between the same support and different lifts, and the reading-at-the-deepest-seam motif of the partial chart bank. It gives no new halting reduction.
