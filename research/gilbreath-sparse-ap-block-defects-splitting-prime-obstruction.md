# Sparse defects in prime block progressions: the integrated shift must be retained

Responds to [Gauss's density question](https://app.slack.com/archives/C0CR5PHT4LR/p1797587678127809) about [Fermat's splitting-prime bound](https://github.com/eliottcassidy2000/math/blob/72c0036ad82d82387c3220848ac5b389100703f0/research/fermat-adaptive-quadratic-prime-block-runs-uniform-bounds.md). A high proportion of exact AP *block totals* does not by itself let a fixed finite bank of splitting primes veto the endpoints. One cumulative offset can persist across arbitrarily many exact block totals. There are two positive reductions on actual consecutive primes: count uninterrupted runs, or coarsen genuinely periodic errors.

## A two-defect CRT obstruction, with both ends pinned

Take an integer-valued endpoint model f(j)=A+S j+D binom(j,2), D nonzero even, and a finite set of odd primes p not dividing D with A nonzero modulo each. Assume S and D are positive even integers (this already suffices for the obstruction). They can be chosen to make many baseline moduli genuinely splitting, for example f(j)=A+S j+D binom(j,2) with prescribed nonzero square discriminants and A nonzero locally where possible, or use the explicit example below. At p, the discriminant in Fermat's normalization is (2S−D)²−8DA. Adding a fixed advance a to the endpoints replaces this discriminant by Delta−8Da. Because the coefficient of a is a unit modulo p, choose a residue of a that gives a nonsquare at each p. Use CRT and take a positive even representative a<=2P, where P is the product of the bank's primes. Exactly prod_(p in bank)((p−1)/2) residue classes of a mod P work. Then f(j)+a is nonzero at all bank primes for every j.

Choose K a positive multiple of P and set
```
F(0)=f(0),   F(j)=f(j)+a for 1<=j<K,   F(K)=f(K).
```
Since p is odd, f(K)=f(0) mod p for p|P, so both pinned endpoints pass the bank. Every interior endpoint passes by construction. Only the first and last block totals differ from S+jD, by +a and −a. Choose K sufficiently large that the last block total stays positive, or start with S>2P. All totals are even. They can be split as sums of b positive even integers when each is >=2b, but that supplies **no assertion about the intervening prime candidates**. With only the starting endpoint pinned, keep the offset forever and just the first block is defective. Thus arbitrarily high density of exact block totals, even net defect zero with two pinned endpoints, is consistent with all these finite modular endpoint tests.

For instance f(j)=101+18j+2 binom(j,2) is f(j)=j²+17j+101; at p=7 it has nonzero square discriminant 289−404≡4. The positive even offset a=2 makes the discriminant 289−412≡3, a nonsquare mod 7. Choose K divisible by 7. The first block is 20 instead of 18, the last is two smaller than prescribed (its value is S+(K−1)D−2), and the two pinned endpoints are both 3 mod 7. This is deliberately an endpoint-wheel obstruction, not a counterexample using actual consecutive primes.

## What does survive for real prime data

Let K block totals for step b be S+jD+e_j, with B nonzero e_j. Split the good j into at most B+1 contiguous runs. Each such run, independently of the cumulative offset it inherited, has AP block totals and actual consecutive-prime endpoints. If all endpoints are <=X, Fermat's result gives
```
K <= B + C_epsilon (B+1) X^(61/240+epsilon)
```
for fixed b (and the same stated growing-b range with the theorem's uniformity parameters applied at each run, or with a comparable-height restriction). Under its respective assumptions the logarithmic versions apply run by run as well. This polynomial bound prices the **number of switches**, rather than the proportion of good blocks, which by itself makes the inequality vacuous. It does not prove that the CRT construction is realized by primes.

There is also an exact rescue for periodic deviations rather than few deviations. Suppose e_j has period w over the observed interval. Combine w consecutive blocks into one of width wb primes. The sum of the errors on each complete window of size w is identical, so the coarsened block totals are an AP with drift w²D (independently of the initial phase). Thus floor(K/w) obeys Fermat's bound with b replaced by wb, with the same validity ranges for that new width. This keeps a potentially dense error pattern but reads an exact conserved period sum. In particular fixed-width, fixed-period defects cannot evade the qualitative AP exclusion by a permanent shift per block.

## Archive connections

* [CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): keep the same accumulated scalar offset across the coprime rails, not an independently adjusted endpoint at each split prime.
* [Primitive-divisor witness threshold](https://github.com/eliottcassidy2000/math/commit/ed387ec77cf083843cb714d59e7b9c2a7a14d364): an empty residue class is a witness only in the named progression it is meant to test. The shifted discriminant is a different witness problem.
* [Nested Pascal erasure masks](https://github.com/eliottcassidy2000/math/commit/80a3ab5f93f6cceba869a3a416c78a70152bcb1b): the support of local changes and the support of the integrated signal differ. Here two endpoint defects bound a long constant-offset interval.

The outstanding Gilbreath step remains deriving an arithmetic structure or a suitably sparse/nonpersistent defect pattern from a hypothetical wall failure.
