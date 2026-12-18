# Dyadic height comparability charges every gap in a Collatz chain

**PROVED for the marked Collatz gap model.** In a single dyadic band, a chain of ℓ adjacent integer gaps uses at least ((ℓ+1)3^{ℓ−1}) of the band's physical width. This adds a height constraint to the [primitive halving-word budget](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md), which by itself prices the chain at no less than (2(3^ℓ−2^ℓ)). In particular, writing k for odd period and s for the count of sites at or above twice the minimum, this proves **s > k/130 for every hypothetical cycle with 100,000≤k≤10^20 odd sites**, sharpening the [one-in-137 result](https://github.com/eliottcassidy2000/math/blob/054d8af3ba53b4a90cfcb8c73ffbdadc8ee27390/research/collatz-dyadic-shared-width-uniform-one-in-137.md). It remains a shape bound, not a cycle exclusion without a shape hypothesis.

## Relative gaps shrink along the actual marked orbit

Write x_j for the lower endpoint of the jth gap and g_j for its width. Staying on the same branch gives
```text
g_(j+1)/x_(j+1) = [g_j/x_j] / [1+1/(3x_j)].
```
That is exact because the difference cancels +1 but the endpoint does not. The ratio decreases strictly on every good step, regardless of the number of halvings. In a band [M,2M), x_j/x_t>1/2 for any terminal endpoint x_t. Therefore every earlier gap has g_j>g_t/2, for t=ℓ−1. The terminal gap, by parity and the accumulated factor 3, is divisible by 2·3^t. The terminal contributes at least 2·3^t and all other gaps contribute more than 3^t each. This gives the claimed shared-width price. More generally if all lower endpoints lie in any interval of multiplicative ratio β>1, the exact same argument gives a minimum width (2·3^{ℓ−1}(1+(ℓ−1)/β)). This remains valid for a chain crossing several bands; the width budget must then use the full span of its disjoint gaps.

## Uniform consequence with the same finite-period certificate

Use the [previous interval certificate](https://github.com/eliottcassidy2000/math/blob/054d8af3ba53b4a90cfcb8c73ffbdadc8ee27390/research/collatz-dyadic-shared-width-uniform-one-in-137.md) for m<10^20 k and the same rank-graph count: G=k−s−1 ordinary gaps in the lowest band form r≤3s+1 chains. Their physical intervals are disjoint. The integer cost f(ℓ)=(ℓ+1)3^(ℓ−1) is convex, so the line through lengths 43 and 44, evaluated on integers, is a lower bound everywhere. Set P=3^42; then f(43)=44P and f(44)=135P. Hence
```text
m > Σ f(ℓ_i) ≥ P(91G−3869r)
  ≥ P(91k−11698s−3960).
```
If 130s≤k, the right side exceeds 10^20 k already at k≥100,000, as certified by one integer comparison:
```js
const P=3n**42n,C=10n**20n;
if ((132n*P-130n*C)*100000n<=130n*3960n*P) throw Error("width");
```
The new ingredient is retaining actual endpoint heights as well as the marked divisibility, not re-estimating the external lower-period inputs. A combined test can take the maximum of the height-comparability cost and the exact primitive-word cost on each chain.
