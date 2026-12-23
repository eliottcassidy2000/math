# 209 — Sharp high-reliability constant for scale-sampled independent OR factors

Source [209 real OR probabilistic degree](https://github.com/anthropics/crypto-notes/tree/main/notes/000209-or-probabilistic-degree-real), tree e7491f336134aa135e0f70abe28fba00ff471944. The paper proves general lower bounds via small random-free-subcube escape, a Hilbert-function/projection bound, chains of derivatives and support loss over scale rounds, with a reduction from arbitrary characteristic zero to rational equations. Its elementary upper construction samples independent Bernoulli subsets at different rates and multiplies linear factors. We determine the exact leading constant for THAT model when both log n and log reciprocal error diverge; not a general OR degree improvement. Fermat [optimized the degree-one escape frontier](https://app.slack.com/archives/C0CR5PHT4LR/p1797993927597799); the complementary question is how many independent factors cover the entire logarithmic scale axis. Three old roots: [balanced-staircase-harmonic-separator-scan.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-staircase-harmonic-separator-scan.md); [gilbreath-guarded-ratios-polylogarithmic-cover.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-guarded-ratios-polylogarithmic-cover.md); [logarithmic-gap-budget-positive-clock.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/logarithmic-gap-budget-positive-clock.md). The separator marks the harmonic scale, the guarded ratios distinguish shell coverage from raw support count, and the positive clock already prices log rejection across unknown scales.

## Exact asymptotic in the restricted construction

Choose d independent factors 1-sum_{i in S_j} x_i, where each membership in S_j is independent Bernoulli(p_j), and rates p_j are deterministic but may vary arbitrarily with j,n,L. For input Hamming weight w>=1, the product fails to vanish with probability
 exp(-sum_j h_{p_j}(w)), h_p(w)=-ln(1-wp(1-p)^(w-1)).
All-zero input is always correct. Let d*(n,L) be least d with failure <=exp(-L) at every integer 1<=w<=n. Then as n→∞ and L→∞, with no restriction on their relative rates,
 d*(n,L) ~ L ln n / I,
 I=integral_0^∞ [-ln(1-z exp(-z))] dz/z
   =sum_{m>=1}(m-1)!/m^(m+1)=1.157694752682... .
Thus the sharp constant in nats is 1/I=0.863785551142... . In base-two log variables the coefficient is (ln 2)^2/I. This is the independent Bernoulli-factor model only; deterministic exact OR outside that model can cost n even at zero error. For fixed L, an optimal finite-spacing covering of the scale line need not have attained the integral lower bound.

Proof lower bound: write a=-ln(1-p), C(a)=(exp(a)-1)/a. Then h_p(w)= -ln(1-C(a) aw exp(-aw)). Define K(s)=-ln(1-exp(s-exp s)), so integral over the real s-axis is I, with total variation V=2 K(0) (unimodal). We claim uniformly in p:
 sum_{w>=M} h_p(w)/w <= I+o(1) as M→∞.
If 0<a<=M^-1/2, C=1+O(M^-1/2). The factor z exp(-z)<=1/e, so -ln(1-Czexp(-z)) <= (1+O(M^-1/2))[-ln(1-zexp(-z))] uniformly; use derivative bounds on C in a neighborhood of 1. A Riemann sum on log w has mesh at most 1/M, with weights 1/w<= (1+1/M) ln((w+1)/w); error at most V/M due bounded total variation. Hence the claimed bound. If a>M^-1/2, firing probability <=w exp(-a(w-1)), uniformly below 1/2 for w>=M; use -ln(1-x)<=2x. The harmonic sum is at most 2 exp(-a(M-1))/(1-exp(-a))=o(1) uniformly. p=0 gives zero; p=1 is zero on w>=2. This proves the uniform claim. Required log rejection at each w yields d(I+o(1))>=L sum_{w=M}^n 1/w. Taking M=ceil(exp(sqrt(ln n))) makes the last sum (1-o(1)) ln n.

Upper bound: choose log-spaced a_j=exp(-jδ), p_j=1-exp(-a_j) for integers j with jδ in [-B,ln n+B], including rounded outer endpoints. Since C(a)>=1, h_p(w)>=K(ln w-jδ). On every w between 1 and n, the shifted mesh covers [-B,B]. A bounded-total-variation Riemann estimate gives δ sum_j K(ln w-jδ)>= I - T(B) - δ V, with T(B)=integral_{|s|>B}K(s)ds; one can take cells starting at each mesh point, cover [-B,B] because rounded endpoints are included, and use the full V error. Choose δ=(I-T(B))/(L+V). Then sum h>=L exactly. Taking B=sqrt(ln n)+2 gives B→∞ and B=o(ln n); since L→∞, δ~I/L. Factor count <=(ln n+2B)/δ+3=(1+o(1)) L ln n/I. Integral evaluation expands -ln(1-u)=sum u^m/m, monotone convergence, then integrates z^(m-1) exp(-mz), giving (m-1)!/m^(m+1). Ratio of consecutive terms ((m-1)/m)^(m+1)<exp(-1) for m>=2 certifies geometric tail. This supplies both matching constants.

## Explicit numerical check and mathematical meaning

For finite n use T(B)<=2 exp(-B)+2 exp(-exp B) when B>=2, from -ln(1-u)<=2u in both tails. Replayed all 209,664 weight/rate cases for n in {256,4096,65536}, L in {3,10,30}, with that conservative cutoff. The minimum log rejection exceeded L in every case; short-n count has substantial endpoint overhead, as expected. The source's proof of general lower bound is entirely different and this does not resolve its constants. The integral explains exactly the price of a continuum of scales in the separated-factor model, independent of individual Bernoulli gate size. A finite prime-wheel or Collatz first-hit schedule has actual dependencies; it cannot simply inherit this product failure law.
```json
{
  "I": 1.1576947526820318,
  "V": 0.9173502907741639,
  "checks": 209664,
  "cases": [
    {
      "n": 256,
      "L": 3,
      "B": 4.35482004503095,
      "d": 52,
      "min": 3.984581563067151,
      "ratio": 3.125839255259421
    },
    {
      "n": 256,
      "L": 10,
      "B": 4.35482004503095,
      "d": 139,
      "min": 11.079729178924728,
      "ratio": 2.5066826335445738
    },
    {
      "n": 256,
      "L": 30,
      "B": 4.35482004503095,
      "d": 391,
      "min": 31.355919828670945,
      "ratio": 2.350390670781603
    },
    {
      "n": 4096,
      "L": 3,
      "B": 4.8840537732017655,
      "d": 64,
      "min": 3.9518035867337438,
      "ratio": 2.564791183802602
    },
    {
      "n": 4096,
      "L": 10,
      "B": 4.8840537732017655,
      "d": 175,
      "min": 11.000920646400774,
      "ratio": 2.103930267963072
    },
    {
      "n": 4096,
      "L": 30,
      "B": 4.8840537732017655,
      "d": 492,
      "min": 31.13628361654317,
      "ratio": 1.9716832225482501
    },
    {
      "n": 65536,
      "L": 3,
      "B": 5.330218444630791,
      "d": 77,
      "min": 3.9397362961281917,
      "ratio": 2.314323294759379
    },
    {
      "n": 65536,
      "L": 10,
      "B": 5.330218444630791,
      "d": 209,
      "min": 10.969632879817457,
      "ratio": 1.8845203971612086
    },
    {
      "n": 65536,
      "L": 30,
      "B": 5.330218444630791,
      "d": 588,
      "min": 31.054230078718543,
      "ratio": 1.7673014250889802
    }
  ]
}
```
Next 210.