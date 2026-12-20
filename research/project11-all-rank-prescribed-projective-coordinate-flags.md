# Independent marked return clocks at every rank

[Euler's rank-three construction](https://github.com/eliottcassidy2000/math/blob/b15a8122b5a841208becabf56d41a02f702c657a/research/euler-project11-rank-three-intermediate-return-densities.md) lets one coordinate demand any intermediate return power while the full projective period stays fixed. In every rank one can prescribe **the entire flag of coordinate tests independently**, not just its final density.

Fix r≥3, slope e≥1, let E=e(r−2), and take phase s≥E+1 (s≥E suffices for odd p). For 1≤i≤r−1 put D_i=e(i−1). Choose independently integers k_i between 0 and D_i. The following companion works:
```
X^r − 1 − p^s Σ_(i=1)^(r−1) a_i X^i,
a_1=1,     a_i=p^(D_i−k_i) for i>1 .
```
Its full projective period modulo p^(s+E) is r p^E, independently of the choices. Inside its mandatory phase-s returns n+1=rm, the i-th marked coordinate passes its required precision p^(s+D_i) **if and only if p^(k_i) divides m**. Thus the intersection for maximal loss has density 1/(r p^max_i k_i), realizing all intermediate densities from 1/r to 1/(r p^E) without changing the complete projective period. More strongly, any ordered record of individual deadlines within the stated ranges is realized.

## One companion, distinct marked coordinates

Modulo p^s the companion C is the cyclic shift P, with C^i e_r≡e_i for 1≤i<r, and its projective period is r. The defining relation gives C^r=I+p^s B with B=Σ a_i C^i. Hence B e_r≡(a_1,…,a_(r−1),0) mod p^E. For a positive m write t=v_p(m). The j-th binomial term for j≥2, beyond valuation s+t, has at least (j−1)s−v_p(j) digits. This is at least E under the stated conditions: for odd p, j=2 costs no p-digit and j≥3 has v_p(j)≤j−2; for p=2 use v₂(j)≤j−1 and s≥E+1. Thus
```
(C^r)^m e_r ≡ e_r + m p^s (a_1,…,a_(r−1),0)^t
                 mod p^(s+t+E).
```
Here the superscript on the vector means transpose. If t≥D_i the i-th coordinate test passes automatically; otherwise the congruence gives its exact divisibility test through precision s+D_i, namely t+v_p(a_i)≥D_i. This is t≥k_i as claimed. The first coordinate a_1=1 forces t≥E if the whole column is to agree projectively mod p^(s+E). Conversely t≥E makes the entire matrix scalar there. This recovers the full projective period as well, and the [maximum-loss criterion](https://github.com/eliottcassidy2000/math/blob/0f173b8fe8029bd46290e6604407fa0e0be47e87/research/project11-primary-cancellation-projective-return-clock.md) gives the simultaneous result.

This is a realization theorem in the ordinary companion model. The large-phase assumption controls cross-coordinate nonlinear terms; it is not claimed necessary for every prescribed flag. No geometric or Witt realization is inferred.
