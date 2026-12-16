# Two explicit local arrow clocks: pure quartic and wild prime degree

Apply the [exact local arrow law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7c1ef854846e7993ecefdbb0944303b0b279306b/sources/project03-local-arrow-stabilization-exact-different-law.md). At sufficiently deep p-adic truncations, a true local automorphism contributes q^max(0,d−ek) distinct images of lifts from k more p-digits, where e is the ramification index and d the different exponent, both from the same completion. Here are examples that separate the exact lag from the object depth.

**Pure dyadic quartic.** Put α⁴=2, K=Q₂(α). Its different exponent is 11 from 4α³; the conjugate proximity maximum, in v(2)=1 units, is κ=5/4, attained between α and −α. The other root separations from α have valuation 3/4 by (1−i)(1+i)=2. The only K-conjugates inside K are α and −α: if i were in K, then K would contain the biquadratic Q₂(i,√2)=Q₂(ζ₈) and would equal it by degree. But the Eisenstein shift (X+1)⁴+1 of the cyclotomic polynomial has derivative of K-valuation 8, not 11. Thus there are exactly two genuine arrows.

At every depth m≥5 in powers of 2 the image sizes from m+k to m are exactly **4096, 256, 16, 2** for k=0,1,2,3, and thereafter remain 2. In uniformizer powers at every depth n≥17 the image size is 2·2^max(0,11−k): one uniformizer digit removes exactly one binary degree of freedom until the genuine two arrows remain.

**Odd wild prime degree.** Over the unramified extension of residue size q=p^f, take α^p=p for p odd. The different is 2p−1; κ=1/p+1/(p−1) from the distance between primitive pth roots of unity. There is only one genuine arrow over the chosen residue identification for automorphisms: the degree-p extension cannot contain ζ_p, whose degree over the unramified base is p−1. At m≥3, the images have exact sizes **q^(2p−1), q^(p−1), 1** at lags 0,1,2.

These examples are local multiplication-table comparisons. Neither a uniform global frame nor a global Frobenius arrow follows.
