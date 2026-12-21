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
