# Height-conditioned decimation: an 82-read cooling tail

Combine [Lagrange's decimated prime-ending bank](https://github.com/eliottcassidy2000/math/blob/0b4c56fa9e68edcf35ab40cf10e70e610346b63d/research/lagrange-gilbreath-decimated-prime-endings-224-read-receipt.md) with the [endpoint-specific incoming-height box](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md). This is a finite comparison of two source budgets, not a reset theorem.

Let j denote the endpoint before appending half-gap a_j, with p_0=3. From the top half-gap parity of a_j, earlier driver parities, and independently supplied row caps U_0,…,U_145, carry the exact interval for independent parity lifts [l,u]. At each fold with allowed driver interval [d,D], use
```
l' = max((l−d) mod 2, d−u, l−D)
u' = max(|l−D|, |u−d|).
```
This gives the same upper bound u(j) at row 146 as the coarse collar proof. After the supplied binary reset, only max(0,u(j)−1) ones are required; any discarded binary drivers preserve or improve the bound. On a stride L that is a power of two, a bank of K prime endings p_j,p_(j−L),…,p_(j−(K−1)L) gives the individual driver parities at depths aL−1, a<K, by high-digit Pascal. Count only depths at least 146.

## Exact results on 1,048,576 consecutive half-gaps

All endpoints j at least the reported lookback and strictly less than 1,048,576 pass their joint height/decimation test. Each K is sharp for the listed stride and exact incoming box: the witness needs the last read. Indices to the left retain the earlier finite certificate.

| stride L | tail labels K | lookback | tight endpoint j | its prime | certified incoming bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 89 | 1408 | 971983 | 15021197 | 26 |
| 32 | 82 | 2592 | 191112 | 2618281 | 30 |
| 64 | 85 | 5376 | 99677 | 1295137 | 21 |

For L=32, trial division independently recovered the sample at p_j=2,618,281 and direct XOR differencing gives 28 paying ones with 81 labels, and 29 with 82. The height box is 30 there, so this is tight for that box, not necessarily for the actual incoming integer.

**Read accounting:** the 82 is the tail on top of the supplied endpoint-specific height certificate. Computing that box from raw prime endings costs a contiguous bank p_(j−146),…,p_(j+1) of 148 labels. Five of these are shared by the 82-label stride-32 bank, giving **225 distinct ending labels** for this complete fixed hybrid. Thus it shortens the stride-32 lookback from 7,136 to 2,592 but is *not* a new record for total fixed physical reads against Lagrange's 224-label cap-77 bank. It does free tail reads if a local height certificate comes independently (e.g. from a capped slice). Cauchy's identical-predecessor large-gap obstruction rules out treating the incoming height as free from a fixed preceding word.

## Replay recipe

1. Sieve primes to 16,290,089, form 1,048,576 consecutive half-gaps from 3. Initialize each candidate height interval to the parity class of a_j in [0,77]. Compute true row maxima U_r while advancing the absolute-difference tableau in place through row 146. At row r and endpoint j>r use parity from the old cell at index j−1−r, and driver interval [d,U_r−((U_r−d)&1)], with d equal to that parity. Update the endpoint box using the displayed formula. (Equivalently, given the inherited caps, recover those parities directly from the contiguous ending bank.)
2. For each L in {16,32,64}, create the bitset A(j)=(p_j−1)/2 mod 2. At high order a advance by A(j) xor A(j−L) with the shift acting on the preceding order, not by updating from a changed entry. Include orders a≥ceil(147/L); the first retained depths are respectively 159,159,191. Count ones and record the first a+1 meeting u(j)−1, treating u(j)≤1 as no suffix needed. Scan up to 150 high orders, beginning each order at j=aL so that all readings are legal.
3. Take the worst first-hit length on endpoints j≥10,000, then check the reported fixed bank directly for all earlier eligible endpoints. The exact replay found no additional failures. The sharp witnesses in the table are all later than 10,000.

## Transfer marks and limits

The [shared-index tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) dictates the five shared physical reads, not a formal subtraction of logical observations. The [registered shift from signed Collatz tables](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) explains why the distinct stride is meaningful only against a fixed endpoint. The [sparse marked boundary transfer](https://github.com/eliottcassidy2000/math/blob/3dff97cde0ca9a6c6e260d59512e6147128fb753/research/riemann-gilbreath-ternary-island-two-count-collar.md) supplies a concrete alternative height measurement to test before buying the full contiguous prefix. The joint finite margin is compatible with arbitrarily long genuine zero collars and arbitrarily large entering height outside this panel. It does not settle Gilbreath.
