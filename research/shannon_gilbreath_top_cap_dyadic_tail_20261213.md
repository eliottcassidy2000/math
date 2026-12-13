# The dyadic tail of the Gilbreath top-cap distribution

Let D(M) be the last depth at which the original normalized height cap M can survive the all-prime congruence test, and let S(t) be the natural density of caps with D(M)≥t. This is a distribution over integer caps, **not** a distribution over actual prime gaps. Build on [the original marked rectangle](https://github.com/eliottcassidy2000/math/commit/08272366d130c055eab1612eca80fbf4521bbf2e), [the scalar reduction](https://github.com/eliottcassidy2000/math/commit/8c66b75606af24a7801af97f1c106e43b67bfd80) and [Riemann's mean](https://github.com/eliottcassidy2000/math/commit/2ab37cb363f5f21f3639b0cf2d2a43d2be677675).

## One exact product, not a mixture over first omitted primes

For t≥2 write B=2^floor(log2 t), and set
```
C_q(t)=1 + [t≤q−3] + max(0,min(q−1,2q−2−t)−1).
```
Then, with products over odd primes,
```
S(t) = product_(3≤q≤B+1) 1/q
       × product_(B+1<q≤t+2) C_q(t)/q .
```
In particular at exactly dyadic depths, the second product is empty: S(B) is the reciprocal odd primorial through B+1.

To see necessity of the first product: at depth t≥2 we must have 3|(M+1). If an odd prime q≤B+1 does not divide M+1, its nonzero long step bounds both marked side lengths by q−2≤B−1. A no-carry sum of two such lengths is then <B, contradicting t≥B. Conversely if all those primes divide M+1, choose the *same* split (k,l)=(B,t−B) everywhere. It is no-carry, and at every later prime q>B+1 its lengths are ≤q−2. On that square the known scalar vacancy test allows r=0 (q divides M+1), r=1 if t≤q−3, and r=2,…,q−1 if r≤2q−2−t, where r=(M+1)^(-1) when nonzero. Thus C_q counts residues of M+1 exactly. Primes above t+2 are automatic by label count. CRT yields the product.

## The dyadic-scale asymptotic

Write θ_odd(x)=sum of log q over the odd primes q≤x. Uniformly for t in each dyadic interval [B,2B),
```
log S(t) = −B + o(B).
```
In particular the asymptotic exponential rates per t have liminf 1/2 and limsup 1, rather than one rate. More precisely when B→∞ and t/B→λ∈[1,2],
```
(log B)/B × [log S(t)+θ_odd(B+1)]
 → integral from 1 to λ of log(2−λ/u) du
 = −[λ log λ+(2−λ) log(2−λ)]/2.
```
Use 0 log 0=0. Thus the within-shell logarithmic correction goes from zero to −log 2 after scaling.

For primes q≥(1+ε)B, the ratio C_q(t)/q is 2−t/q+O(1/B) throughout the relevant window, bounded away from zero. Partial summation with the prime number theorem therefore evaluates that piece of the normalized logarithm as the corresponding integral (the varying endpoint and λ follow from uniform continuity away from 1). For the potentially singular interval B<q≤(1+ε)B, one has C_q(t)/q ≥ c(q−B)/B uniformly in B≤t<2B. To bound the number of q in (B,B+h], use the elementary inequality
```
# {q in (B,B+h]} ≤ log binom(B+h,h)/log B
                 ≪ h(1+log(B/h))/log B
```
for integers 1≤h≤εB; every such prime divides the binomial coefficient. On dyadic distance bands, summing this against O(1+log(B/h)) bounds the normalized contribution by O(ε(1+log²(1/ε))) plus a vanishing rounding term. Let ε tend to zero, which also controls the integrable endpoint λ=2. The claimed integral is elementary. The uniform leading formula follows from the same bound (or by compactness in λ), plus θ_odd(B+1)∼B.

This explains why the original maximum is usually short-lived over cap values but why the extreme logarithmic-scale cases cluster at a dyadic threshold. None of this iterates past the original cap without a new invariant on the derived row.
