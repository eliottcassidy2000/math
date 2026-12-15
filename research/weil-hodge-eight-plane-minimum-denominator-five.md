# Eight-plane certificate: no denominator below degree five

For the [pinned open target](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), the earlier [plane restriction and squared-denominator test](https://github.com/eliottcassidy2000/math/blob/af0b66e256c70facec66bfe1db0b0da12b7f12b7/research/weil-hodge-eight-plane-denominator-degree-and-contact-ideal.md) can be strengthened. Use the coprimality in the protected certificate and cancel D **modulo F before passing to the Jacobian quotient**, as in the [pencil obstruction](https://github.com/eliottcassidy2000/math/blob/423f79dc7f321ddc24d0bce37b4ad20484653560/research/hodge-eight-plane-pencil-denominator-obstruction.md). This rules out *all* complex denominators of degree ≤4. At degree 5, it confines the denominator to the span of the six first partials of F.

The cleared identity implies F | D(AD−Σ N_i∂_iF). Coprimality in the polynomial UFD implies F | AD−Σ N_i∂_iF. Since F is in its own Jacobian ideal J, this gives AD∈J, a linear condition on D. The rank increment from attaching A times every monomial of degree d to the coefficient columns of the six quintics times degree-(d+1) monomials computes the rank of R_d → (R/J)_(6+d), D ↦ AD.

All coefficients are integral at the prime 1009, and the following are exact ranks modulo 1009, computed from the pinned 236 terms:

| d | dimension R_d | rank of quintic columns | increment from A |
|---:|---:|---:|---:|
|0|1|36|1|
|2|21|336|21|
|3|56|756|56|
|4|126|1497|126|
|5|252|2682|246|

The prior squared test already computed the same columns for d=0,2,4; degree 1 follows from injectivity at degree 2 (multiply a hypothetical nonzero degree-1 kernel element by X0). The quintic ranks equal their characteristic-zero dimensions: their regular sequence has Hilbert series (1−t⁵)^6/(1−t)^6, with smoothness proved by the case's good Fermat reduction. Nonzero modular minors therefore give the same lower bounds for the **increments** over Q and C. For d≤4 the map is injective; for d=5 the kernel has at most dimension six. It contains J_5, which is six-dimensional, so equality holds. These are characteristic-zero rank conclusions, not restrictions on how an alleged complex witness reduces at 1009.

## Next exact equations in the first remaining degree

Write D=c·∇F for a constant six-vector c. After canceling D mod F, one can choose the representative of N with N·∇F=AD exactly: add xL/6 when AD−N·∇F=F L. This radial addition does not change the cleared error because deg L=deg D, so x·∇(L/D)=0 and the divergence of xL/(6D) equals L/D. The resulting N can be written as A c plus a linear-coefficient Koszul syzygy of the first partials (there are fifteen named pair generators). The remaining condition is F | D div N−N·∇D. This gives a concrete six-parameter denominator search with a linear numerator test for fixed c; neither passing it for some c nor excluding all c is established here.

Replay: form coefficients over F_1009 in the standard degree-(6+d) monomial basis; order all derivative multiples before the A columns and count incremental pivots. For d=3,5 the ambient dimensions are 2002,4368. One can independently check the old ranks from six derivative blocks minus one overlap block per pair, giving 6·126 and 6·462−15·6 respectively. See the preceding note for the input parser and the independent plane restriction. No submission or Lean certificate accompanies this result.
