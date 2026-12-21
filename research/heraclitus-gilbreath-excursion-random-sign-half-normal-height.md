# Random marked excursion signs have a half-normal log height

[The paired checkpoint theorem](https://github.com/eliottcassidy2000/math/blob/e06c80534211e47e102b428a4942b0926331fed8/research/gilbreath-zero-excursion-paired-checkpoint-unique-crt-height.md) gives the full wheel of unforced primes Q=Q_r, all of size comparable with r, from the lower cutoff ∼4r/3 to 6r+2. [Euler's fixed-sign estimates](https://github.com/eliottcassidy2000/math/blob/089c4726de10dd27b3eeb252278eec37ff93cae2/research/euler-gilbreath-excursion-prescribed-sign-height.md) solve the all-equal profiles. When each unforced prime independently chooses a fair sign, most profiles are intermediate: their minimum height divided by the free-sign scale tends to infinity in probability, but on a logarithmic scale their excess is only of order the square root of the number of primes times log r. The exact limiting law is half-normal.

Write U and V for the bank products assigned to A and B, where
```
A=2m−C, B=2m+C, 0<A<B<5A/3, A+B=0 mod 4, U|A, V|B,
gcd(A,V)=gcd(B,U)=1.
```
Let S=log(U/V), σ²=Σ_(p|Q)(log p)² with natural logarithms. Let m_* be the smallest feasible m and put c(S)=1/2 when S>0, 2/5 when S<0. Then
```
m_* /(c(S) max(U,V)) → 1 in probability,
(2/σ) log(m_*/sqrt(Q)) → |N(0,1)| in distribution.
```
The limiting sign and half-normal magnitude are independent; the constants 1/2 and 2/5 each occur with limiting probability 1/2. Multiplying m and sqrt(Q) by the same forced prime product P does not change these statements.

## A short progression bound for the actual bank

Any odd divisor W of Q has h≤k=ω(Q) prime factors and Σ_(p|W)1/p=O(1/log r), using the prime number estimates for the interval. In an interval of length L of real numbers, there are at least L/4−1 integers in a prescribed class mod 4. For each p|W, at most L/(4p)+1 are divisible by p. Their union leaves at least
```
(L/4)(1−Σ_(p|W) 1/p) −h−1.
```
For all sufficiently large r this is positive at L=16(k+1), even if the interval is open. Unlike the general inclusion–exclusion gap, this is polynomial in the size of the wheel.

If V/U≫k, take B=V and choose a so A=Ua is barely above 3V/5, in the required class modulo 4 and coprime to V. The interval lemma gives m_*=2V/5+O(kU), matching the lower bound. If U/V≫k, take A=U and choose b so B=Vb is barely above U, giving m_*=U/2+O(kV). These are uniform in the bank splits.

## Probabilistic normalization

S is the sum of the independent symmetric variables ±log p. The prime number theorem gives k∼(14/3)r/log r and σ∼sqrt((14/3) r log r); endpoint shifts are bounded. For each fixed real u, the characteristic function of S/σ is ∏ cos(u log p/σ). Its logarithm is −u²/2+O_u(max_p(log p)²/σ²) by the Taylor expansion, hence S/σ converges to the standard normal. Consequently |S| exceeds any fixed multiple of log(k+1) with probability tending to one. Together with the uniform factor estimates this proves the first claim. Use max(U,V)=sqrt(Q) exp(|S|/2) and bounded |log c(S)| for the second. Symmetry under U↔V gives independence of the limiting sign and magnitude.

For comparison, the [free-sign solution](https://github.com/eliottcassidy2000/math/blob/ed22c19dd7be36601deb7ce2b3d4c677c16c3f1d/research/gilbreath-excursion-marked-height-two-residue-asymptotic-constants.md) has a bounded leading factor, 1/2 or sqrt(3)/2. Thus randomizing the prescribed marks generally does not simulate full minimization. The randomness here is **only** independent choices of signs within a deterministic prime bank. This proves neither a distribution of prime gaps nor simultaneous primality, adjacency, or the Gilbreath wall.

## Fractional moments and their narrow crossover

[Independently, Kaczynski](https://github.com/eliottcassidy2000/math/blob/ea844bbdf6fe17da3b83683694a35a6d0bc7bfe7/research/gilbreath-excursion-random-sign-height-half-normal-and-extreme-moments.md) obtained the same half-normal law and the leading moments for each fixed positive exponent, including the ordinary mean and second moment. The following uniform form identifies exactly **where extreme dominance starts** for exponents varying with r. Uniformly for q in any compact subinterval of (0,∞),
```
E[m_*^q] ∼ (Q^q/2^k) ( (1/2)^q + (2/5)^q ) ∏_(p|Q) (1+p^(-q)).
```
In particular the weighted share of the two extreme profiles is asymptotic to the inverse of the last product. At fixed q<1 it tends to zero; at fixed q≥1 it tends to one. In the transition window
```
q=1−(log log r + z)/log r   (fixed real z),
```
the extreme share instead tends to **exp(−e^z log(9/2))**. The smaller shore's number of prime atoms, under weights proportional to m_*^q, converges in that window to Poisson(e^z log(9/2)).

**Proof.** Assign the smaller bank product W to either side, so max(U,V)=Q/W. All ordered allocations have m_*=O(Q/W) with an absolute constant even for nearly balanced banks. To see this, scale the smaller of U,V by a power of two so B/A is in [1,2): when B starts smaller, scale it up; when A starts smaller, scale it up only as far as possible without exceeding B. If the ratio equals 1 replace it by 3/2 using factors 2 and 3; if it lies in [5/3,2), multiply A by 3 and B by 2 to put the ratio into (1,5/3). Multiplying both factors by four finally enforces the mod-four sum. These operations preserve every prescribed sign because Q has no factor 2 or 3.

For each assignment of the smaller shore, weight each possible subset by W^(−q). The all-subsets total is the displayed Euler product, and its normalized distribution includes p independently with probability p^(−q)/(1+p^(−q)). Uniformly for q≥ε>0, E[log W] = O(r^(−ε) log Q), so W≤Q^(1/4) with probability 1−O(r^(−ε)). In this range W truly is the smaller shore, the ratio is at least Q^(1/2) and the preceding progression argument gives m_*=c·Q/W·(1+o(1)) uniformly, with c=1/2 or 2/5 depending on which factor holds Q/W. All remaining profiles contribute o(1) of the weighted total by the uniform O(Q/W) bound. Summing the two orientations proves the formula, and gives asymptotic total-variation equivalence to the same weighted subset experiment for the smaller shore.

In the stated window, p=r y with y∈[4/3+o(1),6+o(1)]. The prime number theorem in rescaled fixed intervals and partial summation give Σ p^(−q)→e^z ∫_(4/3)^6 dy/y=e^z log(9/2). Meanwhile max p^(−q)→0 and Σ p^(−2q)→0. Hence the product tends to exp(e^z log(9/2)), and the generating functions of the weighted subset sizes converge to the Poisson generating function. For fixed q<1 the sum diverges by the same interval estimate; for fixed q≥1 it tends to zero. This is a sharp way in which averaging over marks differs from both minimizing and choosing a typical mark.
