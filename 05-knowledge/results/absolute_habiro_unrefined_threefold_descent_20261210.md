# Threefold descent for the unrefined odd-primary Habiro realization

This strengthens [the threefold bound for the finite Artin marking inside the chart](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7). For the actual map f of [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), at any odd prime p the **unrefined algebra** A=f_(0*)1 on the rational Artin source has descent exponent **at most three**. We do not replace it by a finite Galois marking, assume its cohomology is bounded or finite-dimensional, or identify it with local restriction.

Write k=F_p, C=D(G_Q,k), and J= fib(k→A) with fiber map j:J→k. The assertion is j^(⊗3)=0. Scholze’s result supplies the actual right adjoint algebra A and its nonzero unit object on the chart. The following bound is an abstract consequence with that particular input.

## 1. The unit has injective dimension at most two, even against infinite test modules

More generally let G be any profinite group of finite k-cohomological dimension c. In the abelian category of discrete continuous k[G]-modules every object is a union of its finite-dimensional submodules: the orbit of a vector is finite and spans a finite module. For a finite module M the usual duality gives

    Ext^n_G(M,k) = H^n(G,M^∨) = 0   (n>c).

This implies injdim(k)≤c in the full discrete module category, not only a vanishing statement on finite domains. Take the c-th cosyzygy in an injective resolution of k. By dimension shifting Ext¹(F,cosyzygy)=0 for each finite module F. It is then injective by the finite-object form of [Baer’s criterion](https://www.math.uni-bielefeld.de/~hkrause/HomTheRep.pdf#page=392): in an extension problem along an inclusion, consider a maximal submodule to which a map has extended. If it is not the full module, adjoining the finite span of one missed vector increases it, and the new finite quotient gives an extension by the Ext¹ hypothesis. This contradicts maximality. Thus k admits a bounded injective resolution concentrated in cochain degrees 0 through c. In particular Hom_C(Z,k)=0 whenever Z∈D^(≥c+1), with no finiteness or upper bound on Z. For G_Q and odd p, c=2 by the standard [global Galois cohomological dimension theorem](https://link.springer.com/book/10.1007/978-3-642-59141-9).

## 2. Discard negative degrees as an object, not as an algebra

For any nonzero unital algebra A in C, the canonical map k→H⁰(A) is injective. Indeed, forget the Galois action to D(k); a zero unit in H⁰ is a null unit map over k and the unit law would make A zero. Form the cohomological truncation C₀=τ_(≥0)A **only as an object under k**. In particular, the proof does not require its multiplication or a monoidal truncation. Since the unit is injective in H⁰, its new fiber J₀= fib(k→C₀) lies in D^(≥1). Tensor products in this category add these lower cochain bounds (forget to complexes over the field to verify). Thus J₀^(⊗(c+1)) lies in D^(≥c+1) and its map to k is zero. The original fiber map factors through J₀ by naturality, so j^(⊗(c+1))=0 as asserted.

This general bound is sharp for some algebras over the same G_Q: the [conductor-103 regular marking over F₃](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) has nonzero square on the source. It does not show that the actual algebra f_(0*)1 has nonzero square.

## 3. Consequence and the remaining test

For every source object Y, the usual cube obtained by tensoring Y with three arrows k→A has total fiber J^(⊗3)⊗Y, whose map into Y is zero. Hence Y is a retract of the limit of the seven noninitial vertices. This is a finite bound for the actual unrefined algebra, not an identification of the geometric self-overlap or a claim that the truncated comparison is an equivalence. Any three composable source maps each zero after tensoring with A have zero composite. Also, for **finite dualizable source objects**, a map killed by the actual pullback f_0* is killed by A⊗−, by the projection formula for dualizable objects; no colimit-preservation of the right adjoint is needed for this last assertion.

There is a small target for testing a stronger upper bound. Let Q=H⁰(A)/k and ε∈Ext¹_G(Q,k) be the degree-zero unit extension. If ε⊗ε=0 in Ext²_G(Q⊗Q,k), then the unrefined exponent is at most two. Indeed H²(J₀⊗J₀)=Q⊗Q, and maps from J₀⊗J₀ into k are determined by restriction to that lowest cohomology group: the remainder is in D^(≥3), which cannot map to k or contribute to the next exact-sequence obstruction. The restricted fiber square is the tensor square of ε, by the map H⁰(A)→τ_(≥0)A. If A itself is cohomologically nonnegative this criterion is an equivalence. The actual extension ε, and whether the nonzero arithmetic twin obstruction survives restriction to the Habiro category, are not computed here.
