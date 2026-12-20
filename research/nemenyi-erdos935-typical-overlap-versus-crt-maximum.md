# Typical singleton-prime overlap saves a linear term over the CRT maximum

Let L(n,k) denote the singleton-prime overlap loss of a width-k block as in the [exact CRT maximum](https://github.com/eliottcassidy2000/math/blob/3cbe99d4e96274bbac1d0b08e10b17585409cf48/research/cauchy-erdos935-exact-singleton-overlap-loss.md), and M(k) its maximum over all n. For n uniform in the X integers from X to 2X−1, if k→∞ and k=o(X^(1/4)), then
```
(M(k)−L(n,k))/k → γ + 1 − log 2   in probability,
```
where γ is Euler's constant. The typical saving is about 0.88407 per site compared with the unrestricted CRT extremizer. This is unconditional as an overlap law. It applies at the critical polynomial scale of the conditional height bound, but does not remove the leading k log k or settle #935.

## Exact means under the separate uniform residues

For p<k let the local starting residue be uniform modulo p². Write Y_p for the loss in units of log p and μ_p for this mean. The expected number of sites with valuation one is k(1/p−1/p²). The whole product has valuation one only when precisely one site is divisible by p and that site is not divisible by p². For k/2<p<k the former event has probability 2−k/p, and given it the latter condition has probability 1−1/p. For p≤k/2 the former event is impossible. Hence
```
μ_p = k(1/p−1/p²) − 1_(p>k/2)(2−k/p)(1−1/p).
```
Set μ(k)=Σ_(p<k) μ_p log p. Subtracting this from the exact maximum gives three sums. The ceiling-rounding sum divided by k tends to ∫₀¹(1−{1/u})du=γ by the prime number theorem, using a Riemann sum away from u=0 and θ(εk)=O(εk) at the endpoint. Integer reciprocals in the integrand do not affect the integral. To evaluate it, substitute t=1/u: the integral of {t}/t² on [1,∞) is the sum of log(1+1/j)−1/(j+1) over j≥1, which is 1−γ. The p²-rounding sum is o(k): each error is bounded by one for p≤√k+1, and the rest is bounded by kΣ_(p>√k+1)log p/p²=o(k). Finally the unique-site term, divided by k, tends to ∫_(1/2)^1(2−1/u)du=1−log 2. This proves the displayed constant for M(k)−μ(k).

## Return to actual starts in a block

The variable Y_p depends only on n mod p². Its range has diameter at most three: the number of p-multiples and the number of p²-multiples each vary by at most one across starts, and the final singleton indicator takes values zero or one. Thus |Y_p−μ_p|≤3. The mean of each product (Y_p−μ_p)(Y_q−μ_q), for distinct p,q, vanishes over a whole period p²q² by CRT. Over the X consecutive actual starts its absolute average is at most 9p²q²/X, by discarding complete periods and bounding the remainder. Therefore
```
E[(L(n,k)−μ(k))²] ≪ Σ_(p<k) (log p)²
                        + X^(-1)(Σ_(p<k) p² log p)²
                    ≪ k log k + k^6/X.
```
Chebyshev now gives L(n,k)=μ(k)+o(k) in probability in the claimed range. Unlike the extremizing CRT construction, this estimate is about n in the actual size window, and only uses pairwise periods rather than the product over all p<k. It is a typical correction to the overlap loss, not a new uniform lower bound on the product.
