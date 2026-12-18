# A two-state carry spectrum for all Pascal prefix-cut budgets

The [prefix-subtotal theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f8cb37448a3805ce9b32eea149adeb1a0f26b1f8/abstract-concepts/gilbreath-adaptive-prefix-cuts-dyadic-apex.md) identifies a required cut on a strict tape with a nonzero adjacent apex-coefficient jump at the chosen modulus. Here is the complete prime-power spectrum at arbitrary width **on the all-positive tape**. No claim about other strict tapes or consecutive-prime realizations is needed.

Let w≥4 count gaps, N=w+1, and pin the two endpoint gaps and span as in the earlier results. The free offsets are x_2,…,x_(w−2). Their apex coefficients in the positive tape are signed binomial(w,i); the adjacent jump between i and i+1 has absolute value binomial(N,i+1). Thus its cut index j ranges from 3 to N−3. The number of cuts first required at precision p^(k+1) is the coefficient of z^k in
```
H_(N,p)(z) = [1,0] ∏_(d in base-p digits of N, least significant first) M_d(z) [1,0]^T
             − 2(1 + z^v_p(N) + z^v_p(N(N−1)/2)),
M_d(z) = [[d+1, (p−1−d)z], [d, (p−d)z]].
```
Consequently the exact budget modulo p^k is the sum of coefficients in degrees <k. Only two digit states are needed, regardless of width.

## Proof

In subtracting j from N, the incoming borrow is b∈{0,1}. Of the p possible digits of j, exactly d−b+1 cause no outgoing borrow, and the rest incur an outgoing borrow, recorded by z. Start at borrow zero and finish at zero to enforce 0≤j≤N. The number of borrows is the valuation of binomial(N,j): this follows from the factorial digit-sum formula v_p(t!)=(t−s_p(t))/(p−1), or by adding the digits of j and N−j. The six excluded boundary indices are 0,1,2 and their reflections, giving the subtraction in H.

## Consequences

- For N≥6 there are **no extra cuts modulo p** iff N=p^r, p^r+1, or p^r+2 for some r≥1. Indeed zero-borrow indices are exactly digitwise subchoices. If the largest place a=p^r is at least 3 and N−a≥3, then j=a is an interior zero-borrow witness. If N−a≤2, all permitted subchoices lie at the ends. When p>N, every interior cut is visible (N<p gives all its binomial coefficients units). N=5 has no free cut independently of p.
- For N=p^r≥6 there is a closed budget at each depth k≥1. Set q=p^max(0,r−k+1). A cut is needed iff q divides j, since v_p(binomial(N,j))=r−v_p(j). The count is floor((N−3)/q)−floor(2/q). This includes the width-15 values 0,1,3,5,11. For width 26 (N=27), the ternary budgets at p,p²,p³,p⁴ are 0,2,8,22; the neighboring width 25 has all 21 cuts already visible modulo 3.
- At width 57 (N=58), the same observer needs 12 cuts modulo 2 but only 1 modulo 29; it rises to 53 at 29². The count is a property of the prime-power read, not a topological claim about the degree-57 Moore graph.

The exact calculation was checked against successive binomial valuations for all 346 values of N from 5 to 350 and p=2,3,5,7,11 (1,730 cases). Structurally this borrows the digit-by-digit readout idea from the prefix-cut and Witt discussions: the [Hasse jet cutoff](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) concerns visibility of tail powers, whereas the clock here measures the precision of a physical adjacent transfer. They use digit thresholds, not the same underlying space.
