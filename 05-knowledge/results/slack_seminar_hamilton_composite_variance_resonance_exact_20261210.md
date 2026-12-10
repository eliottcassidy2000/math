# The composite shallow-wrap variance has an explicit divisor resonance

December 10, 2026. Removes the extra depth restriction for composite boards in [the growing-depth horocycle theorem](slack_seminar_hamilton_growing_depth_horocycle_variance_20261210.md), by retaining rather than bounding the residue-grid correction. The joint weak Haar law of the count and work is unchanged. The *critical* second moment can detect composite resonances even as B→∞.

Let B→∞, B=o(q), with q any integer. Sample a uniform nonzero wrap and set Z_q=C_max/sqrt(Bq). Put
```
J0(M) = 1/M+2M sum_(M<n<=2M) n^−2,
D_B(t) = (1/φ(t)) sum_(d|t) μ(d) (t/d) [J0(Bt/d)−1],
R_(q,B) = sum_(b>=1) φ(b)/b² * D_B(b/gcd(q,b)).
```
Then for ζ2=ζ(2),
```
E Z_q² = log(q/B)/(2ζ2)
 + [(3 log 2−1)/2+γ]/ζ2 − ζ'(2)/ζ2²
 + R_(q,B) + o(1).
```
The variance subtracts 128/π⁴ as before. For each q,B the divisor correction is an absolutely convergent, explicit series. Its leading size is
```
R_(q,B)= (J0(B)−1) sum_(b|q) φ(b)/b² + O(σ_(-1)(q)/B²),
J0(B)−1=1/(4B)+O(B^−2).
```

## The untruncated offset kernel

Use the notation of the prior proof: cut at T large and fixed, H=sqrt(q/B)/T; a short rational a/b is captured if |r−qa/b|<=B. In the high second moment, the rational proxy gives the offset test F_b(x)=(1+|x|)^−2 for |x|<=1 and b(1+|x|)<H, zero otherwise. The true-vs-proxy squared error stays O(T^−2) after normalization, up to o_q(1), as in the earlier argument. The threshold-band ambiguity can be handled by the same argument below restricted to b∈[H/3,2H], where the grid replacement error is o(1). The normalized high moment contribution of each reduced fraction is (B b²)^−1 times the sum of F_b over x=(r−qa/b)/B. For b<H/2 the function is the common untruncated F.

For fixed b the shifts qa/b range uniformly over the reduced grid modulo t=b/gcd(q,b). For a full grid of shifts mod t the offset sum divided by B is exactly J0(Bt), because the x-values combine into the grid from −Bt through Bt, including both endpoints. Möbius inversion on shifts gives precisely 1+D_B(t) for the reduced grid, instead of the continuous value 1. Both endpoint copies are needed: they are distinct actual residues in an interior rational capture. At denominator one use the two boundary halves periodically, omitting the identity if desired at cost O(1/B).

The central interval everywhere has the correction used before: with J(s)=1 for s<=1/2 and J(s)=2(1−s) for 1/2<=s<=1, the continuous proxy sum is sum_(b<=H) φ(b)J(b/H)/b². For truncated F_b we do not need its discrete correction explicitly, because its entire discrepancy on b>=H/2 is o(1).

## Why the truncation does not hide another resonance

For any bounded-variation F_b as here, the reduced-grid discrepancy is O(τ(t)/(B φ(t))) after dividing the offset sum by B, by the periodic variation and Möbius argument from the growing-depth note. For b>=H/3, sum its normalized weights using b=gt, g|q:
```
(1/B) sum_(g|q,t>=1, gt>=H/3) τ(t)/(g t φ(t)) = o(1).
```
Indeed split at g=sqrt(H/3). For smaller g the convergent t-series has a power-saving tail O(H^(−1/4)), using τ(t)/φ(t)≪t^(−1+ε). For larger g use the full convergent series and bound the g-sum by τ(q)/sqrt(H/3). Both are o(1) after division by B: B H^(1/4) and B sqrt(H) each grow by a fixed power of q when T is fixed and B>=1, whereas τ(q)=q^o(1) and σ_(-1)(q)≪log log q. This justifies both dropping the clipped-grid discrepancy and extending the small-denominator D-sum to the full infinite series. It also justifies the threshold-strip comparison: its continuous integral weighted over b is O(T^−2), and the strip discrepancy is the same o(1).

Since J0(M)=1+1/(4M)+O(M^−2) by a trapezoidal sum with the two endpoints, the first correction in D_B(t) cancels for t>1 by sum_(d|t) μ(d)=0. The remaining terms are O(τ(t)/(B² φ(t))) using t/d>=1. Summation gives the displayed error off b|q. For t=1 there is no cancellation; J0(B)−1 survives. Now match the continuous high sum against the Haar truncated moment exactly as in the previous note. This gives the claimed asymptotic with R retained, without a lower bound on how quickly B tends to infinity.

## The resonance cannot be omitted uniformly

On a primorial q, the divisor sum sum_(b|q) φ(b)/b² is a product of the terms 1+(p−1)/p² and is of order log log q (compare its convergent ratio to the reciprocal Mertens product). Taking B tending to infinity much slower than log log q therefore lets the positive leading resonance diverge relative to the constant term in the normalized second moment; the O(σ_(-1)/B²) remainder is smaller by a factor O(1/B). Thus the prime-style constant plus o(1) really does fail on some composite boards, even though the count and work still share the same weak Haar limit.

## The entire depth correction has Euler products

The resonance admits a uniform fixed-order expansion
```
R_(q,B) = S_0(q)/(4B)
          + sum_(k=1)^N c_k S_k(q)/B^(2k)
          + O_N(σ_(-1)(q)/B^(2N+2)),
c_k = 2(1−2^(−2k−1)) Bernoulli_(2k).
```
Here S_0(q)=sum_(b|q) φ(b)/b². For k>=1 put
```
F_(p,k)(a)=1+(1−p^(−a))/p
             + p^(−a)(1−p^(2k−1))/(p^(2k+1)−1).
S_k(q) = ζ(2k+1)/ζ(2) * prod_(p|q) F_(p,k)(v_p(q))/F_(p,k)(0).
```
In particular the second correction is always positive; these coefficients retain the full prime-power valuations of the board, rather than just a generic composite error.

To see this, Euler–Maclaurin gives J0(M)=1+1/(4M)+sum_(k<=N)c_k M^(-2k)+O_N(M^(-2N−2)), by taking the difference of the reciprocal-square harmonic sums at M and 2M. In D_B(t), the coefficient at power B^(-2k) is
```
1/[t^(2k−1)φ(t)] * sum_(d|t) μ(d)d^(2k−1).
```
The remainder is O_N(τ(t)/(B^(2N+2)φ(t))) and sums as above. Multiplicativity then gives the Euler product for S_k: if p^a exactly divides q, exponents e<=a contribute sum_(e=0)^a φ(p^e)/p^(2e)=1+(1−p^(−a))/p. Exponents e=a+l, l>=1, contribute p^(−a)(1−p^(2k−1)) times the geometric series in p^(-(2k+1)l). At a=0 this local factor simplifies to (1−p^−2)/(1−p^(-(2k+1))), giving the stated baseline zeta ratio. This also explains why replacing q by a large prime recovers the zeta coefficients of the fixed-depth kernel.
