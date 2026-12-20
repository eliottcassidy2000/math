# The one-query quartic palette budget grows like p log² p

[Hadamard's sharp partition formula](https://github.com/eliottcassidy2000/math/blob/3da68c946c780444eea802e5558aca83d0069abf/research/hadamard-palette-quartic-one-probe-partition-budget.md) counts the minimum number G(p) of named generators for one exact two-relator probability to identify a quartic palette. With M=log p and all logarithms natural, it yields
```
G(p) = (6p/π²) [ M² + 2M log M + (log 3 − 2)M
                        + (log M)² + (log 3) log M + O(1) ].
```
The doubled harmonic class changes this by only O(log² p) generators relative to assigning the cheapest codes to the ordinary classes. In contrast, replacing the average code weight by the maximum loses an order-p log p term.

## Invert the cumulative partition count, then subtract the mean deficit

Put a=π√(2/3), and let A(n) count partitions of weight at most n. The first term of the [Hardy–Ramanujan partition expansion](https://doi.org/10.1112/plms/s2-17.1.75) gives p(n)=exp(a√n)/(4√3 n)·(1+O(n^(-1/2))). Two discrete summations give
```
A(n) = exp(a√n)/(2a√3 √n) · (1+O(n^(-1/2))),
Σ_(j=0)^(n−1) A(j) = exp(a√n)/(a²√3) · (1+O(n^(-1/2))).
```
For the first summation, the successive differences of exp(a√n)/√n match (a/2) exp(a√n)/n to the required accuracy; summing the error O(exp(a√n)/n^(3/2)) gives O(exp(a√n)/n), as seen by differencing exp(a√n)/n. For the second, use the successive differences of exp(a√n) and sum the error by the first estimate. The omission of the last A(n) is within the stated error.

Let R=(p−1)/2 and n be the weight of the Rth cheapest partition, counting ties. Then A(n−1)<R≤A(n), and both endpoints have the same displayed leading term with O(n^(-1/2)) relative error. Each weight below n is used in full, so the sum of the R cheapest weights is exactly Rn−Σ_(j<n)A(j), even when the last tier is partially used. The harmonic surcharge is at most ceil((n+1)/2), since there is at least one partition of every integer weight. Thus G/(8R)=n−2√n/a+O(1).

For completeness, set y=a√n, L=log R, c=log(2√3). The cumulative formula gives L=y−log y−c+O(1/y). Inverting once more yields y=L+log L+c+(log L+c)/L+O(1/L). Therefore
```
a² G/(8R)=L²+2L log L+(2c−2)L+(log L)²+2c log L+O(1).
```
Substitute L=log p−log 2+O(1/p). The O(1) is uniform as odd p grows. The leading equality is about an exact oracle output, not how many noisy samples it takes to estimate the probability.

An exact integer partition replay reproduces the small published budgets and reaches R=10^24 in a finite check: the final ordinary tier has weight 558 and the budget is 4,319,332,308,169,495,924,088,855,376 generators for that abstract R. The recurrence adds part sizes one by one, so it uses no approximate partitions or prime-density assumptions.
