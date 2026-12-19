# Prime-truncated powerful windows keep the same fractional-cover exponent

The [prime-truncated finite-box law](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) has a complementary Haar statement. Fix θ>0 and t>0, and keep only primes ≤X^θ in each powerful-part reading. At thresholds T^a with T=X^t, the square-only, cube-only and mixed-window events still have density **X^(−tη+o(1))** in the prime-truncated Haar law, with the *same* cover exponent η as the untruncated model. This concerns the power, not the leading log factor or constant.

The upper bound follows from domination by the untruncated window law. For the lower bound start from an optimal layer cover. For a positive coordinate u at a layer having least valuation r, choose any fixed integer m with tu/(rm)<θ. Split the burden into m equal pieces. For each piece assign a disjoint fixed prime progression bank in
```
[X^(tu/(rm)), 2X^(tu/(rm))].
```
All these primes fall below X^θ for large X. One valuation-exactly-r mark in each bank supplies a product at least X^(tu) at the named site and layer. Give *every* piece a separate prime progression, across sites and layers. CRT independence multiplies the success probabilities. The exponent paid by the m banks is precisely (1−1/r)tu, the same as before splitting; only a fixed power of log X is lost. Thus the lower bound reaches the same η. The argument extends to any nested list of fixed valuation cutoffs by using atoms at their least possible retained valuations.

Combining with finite-box transfer for a model reading no primes above X^θ, the same exponent holds over actual integers whenever tη<(r_min−1)(1−θ)/r_min, where r_min is the smallest read valuation. In particular a cube-only single window has exponent 2t/3 and the truncated test transfers for t<3(1−θ)/4. This does not restore the full untruncated tail in that larger range: deleting large primes changes the event and may change its logarithmic factor or constant.

The construction is a deterministic division of the cover burden, not an assertion about typical smoothness of n or shifted primes. No pointwise upper bound follows.