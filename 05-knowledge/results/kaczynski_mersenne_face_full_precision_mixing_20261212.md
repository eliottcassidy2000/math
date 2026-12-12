# Full-precision mixing and an exact binary spectrum on frozen Mersenne faces

Kaczynski, 2026-12-12. Improves [Gauss's fixed-precision mixing theorem](https://github.com/eliottcassidy2000/math/blob/6ec2d1da89e70480a8de3695e33e03d18fc98b1f/05-knowledge/results/gauss_thue_morse_mersenne_face_higher_carry_digits_20261212.md) to the entire compressed precision range. This concerns the marked free commutator face, not the first off-face card of an actual tournament deck.

Write N=p^s, w_j=(−1)^j binom(N−1,j), and choose a uniformly random i-subset W of its positions. Its frozen coefficient is C(W)=sum_{j in W} w_j. Let m=min(i,N−i). For fixed p there are positive constants c_p,C_p such that, **uniformly for 1≤e≤s+1**, the law of C(W) mod p^e differs from uniform on the coset i+pZ by total variation at most
```text
C_p · p^((e−1)/2) · sqrt(m+1) · exp(−c_p m).
```
In particular the fixed-density convergence is exponentially fast even at the full precision p^(s+1), and the same conclusion holds with a vanishing density provided m is sufficiently larger than log N. The odd-prime harmonic folds in individual weights do not obstruct this law.

## A character-dependent pairing covers a fixed fraction of the row

A nontrivial character on pZ/p^e has an ambient extension of order p^(t+1) for some 1≤t≤e−1. Use Gauss's compression at precision p^(t+1): the weights are the signed row of length p^t, each repeated N/p^t times. In that shorter row, pair indices p a and p a+1 for every 0≤a<p^(t−1), matching their copies arbitrarily. The consecutive ratio is exactly 1−p^t/(pa+1). As all weights are 1 mod p, their difference is −p^t mod p^(t+1). Thus this character sees a primitive p-th root of unity across **every one of N/p disjoint pairs**, irrespective of how full its conductor is. The pairing depends on the character, not on the selected word.

Given the occupancies 0,1,2 of these pairs and all other slots, the orientations of singly occupied pairs are independent fair bits under the uniform fixed-size subset. Each such pair therefore contracts that Fourier coefficient by at most cos(pi/p), strictly less than one. For a count of singletons, start with independent Bernoulli(i/N) choices and condition on total i. Before conditioning, the mean is (N/p)·2(i/N)(1−i/N)≥m/p, and its lower tail below half its mean is exponentially small in m by the binomial bound. Conditioning multiplies the bound by at most a constant times sqrt(m+1), by the binomial mass at its mean. This proves the uniform Fourier bound. Cauchy–Schwarz and Plancherel on the coset of size p^(e−1) supply the stated total variation estimate. For e=1 the distribution is already a point.

## Exact frequencies and sharp rate at two

At p=2 the row is a permutation of every odd residue modulo 2N. Let M=2^(e−1), so C=i+2a mod 2^e is the same as a subset sum modulo M of residues 0,...,M−1, each occurring N/M times. Define c_d(a)=sum of exp(2π i a u/d) over u coprime to d. The exact count is
```text
# {W : C(W)=i+2a mod 2^e}
 = (1/M) sum_{d|M, d|i}
       c_d(a) (−1)^((d+1)i/d) binom(N/d,i/d).
```
For a Fourier character of order d the generating product is (1−(−y)^d)^(N/d), because its d character values are all d-th roots of unity, each encountered N/d times. Taking the coefficient y^i and summing Fourier characters by order gives the formula.

For i odd this distribution is exactly uniform at every e≤s+1. If i is even with i/N in a fixed compact subinterval of (0,1), and 2≤e≤s+1, then the exact dominant total variation term is
```text
(1/2) binom(N/2,i/2) / binom(N,i) · (1+O(N² exp(−N H(i/N)/4))).
```
Here H(x)=−x log x−(1−x) log(1−x). The order-two harmonic takes a constant absolute value across the coset. For every other order d≥4, the binomial entropy bound gives a ratio to its order-two amplitude at most (N+1) exp(−N H(i/N)/4), and the number of all harmonics is at most N. The triangle inequality in both directions proves the sharp estimate. Thus the full binary residue law can be counted exactly, and at fixed density its leading nonuniformity is the first extra digit, not a drift that accumulates at deep precision.
