# Exact two-branch height budget on the Pell rail

This complements the [Pell lower bound via synchronized periods](erdos-367-935-pell-logarithm-squared-lcm-lower-bound.md) and the [smooth-prime bound on general offsets](fermat-erdos367-935-pell-growing-prime-obstruction.md). It does not prove either all-starts upper bound. On the particular two-powerful-site rail, it separates ordinary lift depth, which can contribute at most four powers of log n, from the initial exceptional depth.

Set α=3+√8, α^j=x_j+y_j√8 and N_j=8y_j². For an odd prime p write h_p for the least positive exponent giving α^h=−1 modulo p, if such an exponent exists, and w_p=v_p(α^(h_p)+1) in the unramified quadratic algebra. In the split case the two valuations coincide because the two conjugates are inverses. For K_j=(2j−1)(2j+1) the exact rule is:

- p divides N_j+2 iff one of 2j−1 and 2j+1 is an odd multiple of h_p. Only one can qualify. In particular h_p must be odd.
- At a qualifying p the exponent in N_j+2 is w_p+v_p(K_j).

Indeed 4(N_j+2)=α^(−2j)(α^(2j−1)+1)(α^(2j+1)+1), with the equality understood up to a unit factor of α (multiplying out gives the displayed equality exactly). Both terms cannot vanish at an odd p, since then α²=1 and its value would have to be −1; the latter is impossible at odd p by α+α⁻¹=6. The usual odd-prime lifting of 1+unit at −1 gives the valuation, and p does not divide h_p since the norm-one residue order divides p−1 or p+1. The prime 2 contributes nothing to B₂(N_j+2), since N_j is divisible by 8.

**Consequence.** Put
```
E_j = ∏_(qualifying p with w_p≥2) p^max(0,w_p−v_p(K_j)).
```
Then
```
B₂(N_j+2) ≤ K_j² · E_j.
```
For w_p=1, a contributing prime has v_p(K_j)≥1 and its exponent 1+v_p(K_j) is at most 2v_p(K_j). At the remaining primes the definition of E_j pays exactly the positive excess above the same cap. Thus the entire portion due to the ordinary lift is at most (log N_j)^4 up to a fixed constant. Any fixed power gain above N_j² on this particular rail must come from the explicit exceptional initial-depth factor E_j (at the #935 product level the three-site overlap costs at most 2, by the marked-block conversion).

The two slots 2j−1 and 2j+1 are odd and coprime; their ordinary lift contributions are independently bounded by the squares of their own slots. A construction forcing one of the two slots only uses a one-sided square budget. This reformulates the next Pell test as understanding exceptional first occurrences or a joint two-slot arrangement rather than adding more ordinary marks to one slot. It supplies no bound on the exceptional factor and does not control other starting integers.
