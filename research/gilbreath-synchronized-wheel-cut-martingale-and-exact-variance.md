# Synchronized wheel cut imbalances form an exact CRT martingale

Use the [full-histogram directed transport bound](https://github.com/eliottcassidy2000/each-problem/blob/e4b67cfeeeccf8996988d014ef0f29f5ac3322de/gilbreath/synchronized-wheel-uniform-prime-mass-transport.md). For a squarefree odd wheel W>1 synchronized by H≡−2, let a=(W+1)/2, g_j=1_{j−a is a unit}−1_{j is a unit}, and P_W(j)=Σ_{i=0}^j g_i as in that paper. The mean, variance and cross-wheel covariance of the cuts are exact. Use φ_W=φ(W)/W, ω for the number of distinct prime factors, and a uniformly random cut J mod a common multiple of the wheels. Then
```
E P_W = 1 − φ_W/2
Var P_W = (2^ω(W) φ_W − φ_W²)/4
Cov(P_U,P_V) = (2^ω(gcd(U,V)) φ_lcm(U,V) − φ_U φ_V)/4.
```
For successive wheels adding one fresh odd prime at a time, choose consistent uniform CRT coordinates for J. The normalized statistic (2−2P_W(J))/φ_W is a martingale, with variance 2^ω(W)/φ_W−1. It keeps the precise conditional expectation under adjoining primes; the peak imbalance, used by the transport bound, is a different statistic.

## Proof

For any odd d let σ_d(j) be +1 on the first (d+1)/2 residues mod d and −1 on the last (d−1)/2. By inclusion-exclusion for being a unit, the prefix contribution of d>1 is μ(d) times the prefix of 1_{i≡a mod d}−1_{i≡0 mod d}. The latter prefix is −1 when j mod d precedes (d+1)/2 and zero otherwise. Add the d=1 term back using Σ_{d|W}μ(d)=0 to obtain
```
2−2P_W(j) = Σ_{d|W} μ(d) σ_d(j).
```
For odd d,e let g=gcd(d,e). In a fixed residue class j=r mod g, the excess of plus over minus signs in σ_d is +1 if r is in the first (g+1)/2 residues and −1 otherwise. Therefore its conditional mean is (g/d)σ_g(r). The corresponding mean for e is (g/e)σ_g(r). The two remaining CRT components are conditionally independent because (d/g,e/g)=1. Hence E(σ_d σ_e)=g²/(de), and Eσ_d=1/d.

The mean of 2−2P_W follows by Euler product. In its cross moment with 2−2P_V, the double divisor sum factors prime by prime: a prime belonging to both wheels contributes 2(1−1/p); a prime belonging to just one contributes 1−1/p. This proves the covariance formula. Finally for a fresh p, conditioning on J mod W gives E(σ_{dp}|J mod W)=σ_d(J)/p for every d|W. Pairing the divisors d and dp gives the conditional multiplier 1−1/p, exactly the same multiplier as φ_W→φ_{Wp}. This proves the martingale statement.

For the synchronized 15015 wheel, φ_W=384/1001 and the exact variance is (32·384/1001−(384/1001)²)/4, about 3.03. This is a count over finite cuts of the uniform target histogram. It is not a probabilistic assumption about actual primes or an unconditional new location bound.
