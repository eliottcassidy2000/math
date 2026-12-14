# Long low-average Gilbreath runs must occupy unusually sparse prime spans

Apply the [total-span simplex](https://github.com/eliottcassidy2000/math/blob/f6738478e5fbc781b7700b6d8cba7aedc9e5b39c/research/gilbreath_growing_sieve_total_span_simplex_factorial_saving.md) to both the first input gaps and the complete output vector. This sharpens the [bounded-palette maximum estimate](https://github.com/eliottcassidy2000/math/blob/1ce23c64d1101ccc90fc570aaf99502bcd8fced5/research/hardy_gilbreath_growing_joint_sieve_conditional_bounded_height_run_20261214.md): no cap on individual input gaps is needed and large output outliers are allowed.

Let R consecutive normalized heights at depth d≥1 have mean at most A≥0. Let μ be the average half-gap of their d+R supporting input gaps, and H their prime span plus one. Assume every supporting prime exceeds H^(1/4), as in a local band near X of width ≤X for sufficiently large X. Then, with absolute implicit constant,
```
log(2+R) ≪ 2^d(1+A)(d+1) log(3+μ)
              · [1+d+log(2+A)+loglog(3+μ)].
```
At fixed d and fixed upper bound on A, a long run forces μ≥exp(c_(d,A) log R/loglog(3+R)). This is unconditional for such actual prime windows; it constrains their local mean, not how dense every prime interval must be.

## Proof

Put L=log(3+μ), r=ceil((d+1)L), and k=d+r+1. If R<4(d+r) the claimed inequality is immediate. Sum the supporting total half-gap spans over all contained length-r output blocks. Each input gap occurs at most d+r times and the full input sum is μ(d+R). Sum the output heights over the same blocks: each occurs at most r times. By Markov and R≥4(d+r), at least R/2 blocks have supporting half-gap span at most 16μ(d+r) and output-height sum at most 16(1+A)r.

In a good block the first d positive half-gaps lie in an integer simplex, giving at most [C(1+μ)(1+r/d)]^d choices. The entire output vector lies in a nonnegative integer simplex, giving at most [C(1+A)]^r choices by the binomial bound. For each prescribed output the newest-gap inverse has at most 2^d preimages by backward branching through the scalar shared-tape folds (reflect the left/right convention if needed). Thus the possible input gap patterns number at most
```
[C(1+μ)(1+r/d)]^d · [C 2^d (1+A)]^r .
```
This uses no sign independence and imposes the two sum constraints jointly through reconstruction; the product is an upper count of possible encodings.

For each pattern, apply the [explicit growing tuple bound](https://github.com/eliottcassidy2000/math/blob/1ce23c64d1101ccc90fc570aaf99502bcd8fced5/research/hardy_gilbreath_growing_joint_sieve_conditional_bounded_height_run_20261214.md#sharper-selberg-cutoff-only-one-factor-of-logloglog-x) in the interval of length H containing the run. It counts at most H[C k loglog(3H)/log H]^k possible starts, as soon as log H exceeds a large absolute multiple of k loglog(3H). All tested prime labels exceed the sieve cutoff, and patterns with offset span greater than H are discarded. Dropping the consecutiveness requirement from the sieve count is an upper bound; it does not change the count of qualifying starts on the left.

Combining with ≥R/2 starts and H/R≪1+μ contradicts any log H above a sufficiently large multiple of
```
2^d(1+A) k · [1+d+log(2+A)+log k].
```
Indeed at that threshold the tuple factor is ≤[exp(−C_0)/(C 2^d(1+A))]^k and decreases as H grows. The log cost of the first d choices times H/R is O((d+1)L+d log(1+r/d))=O(k). Absorb it by choosing C_0 sufficiently large. Now R≤H and k≍(d+1)L give the desired bound. For the inverse statement at fixed parameters, either μ≥R already or loglog(3+μ)≤loglog(3+R).

## What remains

If μ=O(log X), the low-average run has length exp(O(loglog X·logloglog X)) at fixed d and A, with no assumption on the largest gap. Conversely a length exp((log X)^ε) low-average run at fixed d must sit in a span with μ larger than every fixed power of log X. A parity or fixed odd-prime divisibility run can have large mean height and is not covered. The result does not prove the density needed at every input span to obtain a uniform all-start bound.

The structural connection is literal: two nonnegative coordinates under a common sum give triangular-number counts, and the higher-dimensional simplex counts the corresponding budgets here. The fold couples these two counts by a triangular inverse without granting all pairs of input and output choices as actual prime packets.

## Growing modulus: a quotient simplex, without separating literal zero

If every output is divisible by an integer m≥2, count the vector of **quotients** by m in the output simplex; no positivity is needed. The integer sum bound improves by replacing A with A/m, with the rest of the proof unchanged. Each actual height is ≤ the maximum of its d+1 input gaps, hence its sum over the run is at most (d+1) times the input half-gap sum. In the nontrivial range R≥4(d+r) one may take A≤2(d+1)μ. Consequently any entirely divisible run obeys
```
log(2+R) ≪ 2^d(d+1)(1+(d+1)μ/m) log(3+μ)
        · [1+d+log(2+(d+1)μ/m)+loglog(3+μ)] .
```
(The short range is already trivial.) At fixed d, on any actual span where the tested odd modulus is comparable to or larger than the measured mean μ, the conditional-on-density near-polylog cutoff now applies to **all** multiples, including zero, with no extra assumption on the mean height. For example, if μ=O(log X), moduli m≫log X suffice. For a fixed small modulus the factor μ/m remains large; in particular the method does not settle parity or mod 3.
