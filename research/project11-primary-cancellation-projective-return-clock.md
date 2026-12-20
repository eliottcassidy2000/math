# A projective return clock governs maximal primary cancellation

[Euler's dense example](https://github.com/eliottcassidy2000/math/blob/27fbf0bfa45f195cac5562a10cd405286b57fb10/research/euler-project11-primary-depth-sharp-cancellation-range.md) attains every loss from zero to r−1. In fact **every** uniform-slope link with unit endpoint attains maximal loss infinitely often at every precision phase. The return clock is projective, not the ordinary order of its companion, and the full set of maximal losses lifts by a precise finite condition.

Let V(t)=1+v_1t+⋯+v_rt^r over Z_p with r≥2 and v_r a unit. Let C be the companion updating the consecutive reciprocal coefficients b_n=[t^n](1/V). Thus the state at n is (b_n,…,b_(n−r+1)); its next state comes from the row (−v_1,…,−v_r) and unit subdiagonal. Put L_j=min{l>0:C^l is scalar mod p^j}. For a uniform slope e≥1 write the precision in unique form d=e n+s with 1≤s≤e. Then the [reciprocal-cutoff loss](https://github.com/eliottcassidy2000/math/blob/032a028941be72234437854725bf4fb9bb1e54b5/research/project11-primary-depth-reversed-link-reciprocal.md) is
```
δ_s(n)=n−max{k≤n : b_k≠0 mod p^(s+e(n−k))}.
```

For n≥r−1, maximal loss δ_s(n)=r−1 occurs exactly when the first r−1 coordinates of C^(n+1)e_r vanish modulo p^s,p^(s+e),…,p^(s+e(r−2)), in that order. Consequently put Q=s+e(r−2). The maximal-loss set is periodic modulo L_Q in the indicated range, contains every n≡−1 mod L_Q, and is contained in n≡−1 mod L_s. Its density is between 1/L_Q and 1/L_s and is at least 1/(L_s p^(e(r−2))). For r=2 the lower and upper criteria coincide: maximal loss occurs exactly when L_s divides n+1. The mod-p zero-run version for all r uses the single progression L_1 | n+1.

## Proof

Extend the recurrence backwards using the unit last coefficient. The prescribed zeros at −1,…,−r+1 and b_0=1 give b_(−r)=−1/v_r, hence the state at −1 is a unit times the last coordinate vector e_r. The stated coordinate conditions are exactly the vanishing tests for b_n through b_(n−r+2) in the cutoff formula. If they hold, b_(n−r+1) is a unit, since the state at n is primitive and all its other coordinates vanish mod p. Thus the formula stops there; conversely a maximal loss requires all those vanishing tests.

Over each Z/p^j, e_1 is cyclic: the first r vectors e_1,C e_1,…,C^(r−1)e_1 have unit triangular transition matrix. So is e_r because C e_r=−v_r e_1. Therefore a matrix C^l that sends e_r to its own unit line mod p^j is scalar there, as commutation with C propagates the identity to the whole cyclic basis. This proves both inclusions and exactness in rank two. Multiplying by C^L_Q only rescales the entire state by a unit mod p^Q, proving periodicity. Finally L_s | L_Q | L_s p^(Q−s): after removing a unit scalar from C^L_s, successive p-th powers increase the congruence to the identity by at least one p-digit, also at p=2.

This identifies the clock of the deepest cancellation in a supplied ordinary link. It does not identify the ordinary arithmetic mode with a Witt or geometric Frobenius.
