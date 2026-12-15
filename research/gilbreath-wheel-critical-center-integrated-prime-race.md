# The critical wheel center reads an integrated inert-prime error

The [discrete primorial correction](https://github.com/eliottcassidy2000/math/blob/a1f467d8354b99634f71b5579650e3335181bfdb/research/gilbreath-wheel-primorial-reference-cube-root-upgrade-cost.md) determines the positive upgrade cost. At the *smooth* benchmark the remaining signed comparison is not the raw inert-prime counting error: the budget coordinate cancels its local boundary term.

Put y=log X, and let z be the largest inert prime whose squared inert prefix (starting at 5) fits the log budget. Let B(t)=2Σ_(5≤p≤t,p≡2 mod 3) log p, E(t)=B(t)−t, and g(t)=log(1+1/t)/(2 log t). As above put P(z)=(5/6)∏_(5≤p≤z,inert) p/(p+1). Then
```
log[P(z)/(C/√log y)]
 = −∫_z^∞ E(t)g'(t) dt
   + O(1/z + E(z)^2/(z² log z)).
```
This gives a direct characterization of what would have to be estimated to settle the exact center. No sign or oscillation theorem is claimed here.

To prove it, write the finite Euler product as −∫g dB plus its fixed ramified constant. Subtract the smooth logarithm and use the [Mertens normalization in the fixed progression](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) at infinity. With the tail excluding the prime at z, integration by parts gives
```
log[P(z)/(C/√log z)]
 = −g(z)E(z) −∫_z^∞ E(t)g'(t)dt + O(1/(z log z)).
```
The same formula can be checked by differentiating the difference: its discontinuities are exactly the prime jumps and its derivative between primes is 1/(2t log t). The smooth correction is small because g(t)−1/(2t log t)=O(1/(t² log t)). All integrals converge by the quantitative fixed-progression PNT.

The actual y satisfies y=z+E(z)+O(log z), since the next inert prime contributes only its log cost and is (1+o(1))z. Taylor expansion of (1/2)log(log y/log z) now gives g(z)E(z)+O(1/z+E(z)^2/(z² log z)). This cancels the local boundary term. The argument uses the known arithmetic budget, not an assumption that the prime cutoff equals log X exactly.

In particular, *under the usual GRH prime-count error for the fixed progression* E(z)=O(√z log²z), the remainder is O(log³z/z), smaller than the positive cube-root upgrade of size z^(−2/3)/log z. Combining with the discrete upgrade formula, the log of the optimum omitted fraction relative to C/√log y is therefore the integrated term above plus (3^(4/3)/4+o(1))z^(−2/3)/log z under that hypothesis. This is only an analytic reduction for a finite sign-edit wheel statistic, not a proof about prime gaps or GRH.
