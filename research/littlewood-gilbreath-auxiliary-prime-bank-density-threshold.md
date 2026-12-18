# Generic auxiliary primes cross a sharp bank-size threshold

The [best fixed-bank bit](https://github.com/eliottcassidy2000/math/blob/e9c82a4f5420dc86da8c0e74f70e4ecd78b10033/research/gilbreath-fixed-kummer-sensor-optimal-quotient-order.md) sees the fraction `1−1/D` of the leading signed shell difference, where D is the order of the 3-column modulo the other support columns. Instead of optimizing the prime one at a time, here is the probability that an unselected bank has a usable bit.

Let the fixed support contain k≥2 primes including 3. For a prime character order L and a bank of j primes selected from Q≡1 mod L, the conditional limiting probability of attaining D=L is exactly
```
sum_(r=0)^min(j,k−1) [rank_count_L(j,k−1,r) / L^(j(k−1))] (1−L^(r−j)),
rank_count_L(j,n,r) = product_(i=0)^(r−1) (L^j−L^i)(L^n−L^i)/(L^r−L^i).
```
Otherwise D=1, so the bank sees none of the leading difference. In particular, for fixed k and j as L grows, the success probability is asymptotic to `L^(j−k)` for 1≤j<k, and the failure probability is asymptotic to `L^(k−1−j)` for j≥k. The transition is at exactly k auxiliary primes, not at the size of the cyclic alphabet. These are conditional densities among ordered prime tuples, with the prime search cutoff tending to infinity first for each L. There is no uniform prime-size estimate.

For support {2,3,5} and L=7, one, two, three and four auxiliary primes succeed with respective probabilities
```
6/343 ≈ .01749
16176/117649 ≈ .13749
34703766/40353607 ≈ .85999
13559618400/13841287201 ≈ .97965
```
Success means seeing 6/7 of the leading shell signal. This uses one bit computed from the *joint* report, not a claim that a single prime computes that bit.

## Why the matrix law is exact

For odd L the [Kummer relation test](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) gives the full character group. For L=2 the same follows from the [even-order criterion](https://github.com/eliottcassidy2000/math/blob/645173cd8e90934dd90e3029de60ea9addb4af41/research/gilbreath-signed-shell-even-kummer-exact-obstruction.md), since no positive quadratic conductor divides 2. Chebotarev gives each scalar orbit its uniform-vector weight, conditioned on Q≡1 mod L. Row rescaling by nonzero scalars does not change the event, so one can work with independent uniform rows. Independence here comes from the product count of ordered prime tuples; exclusions of repeated primes have limiting relative cost zero.

Remove the 3-column and call the remaining matrix B. Given that B has rank r, the independent 3-column is outside its image with probability 1−L^(r−j); outside means D=L. Counting a rank-r matrix by full-rank factorization and dividing by the number of possible bases gives the displayed rank formula. For j<k the first rank defect of B has probability asymptotic to L^(j−k), deeper defects are lower order, and conditional success at that defect is 1−1/L. For j≥k the usual rank is k−1 and its conditional failure is L^(k−1−j); defects only decrease that conditional failure.

## Higher prime-power alphabets

For odd L and order L^a there is an equally direct Smith-register answer. Condition on the unmarked matrix B. Write the cyclic factors of its cokernel over Z/L^a as `Z/L^(e_i)`, allowing e_i=0, and padding free rows with e_i=a. The independent 3-column is uniform in this cokernel. Thus
```
Pr(D divides L^s | B) = L^(−sum_i max(e_i−s,0)),    0≤s≤a.
```
This supplies every signal quantile after averaging over B; it separates a loss from rank deficiency from the extra loss caused by shallow valuations. The calculation concerns the signed wheel-phase model, not actual prime runs.
