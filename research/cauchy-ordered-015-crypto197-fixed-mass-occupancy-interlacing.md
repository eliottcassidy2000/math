# Ordered 15/223 — equal-capacity occupancy polynomials have only real roots

[000197 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000197-two-source-extractors-negligible-error) scoped to the abstract ballot/block-NOR discussion. Here is an independent probability theorem for equal-sized finite boxes with a fixed total number of marked sites. No extractor design, security analysis, attack, seed-selection or protocol extension is attempted.

There are n boxes of b named sites each. Choose exactly k of the nb sites uniformly without replacement. Let J count the nonempty boxes. This is the complement of the number of empty boxes; it is also a standard model for independently named groups under a global fixed-mass constraint. Define the unnormalized occupancy polynomial A_k(t)=sum over ordered k-tuples of distinct sites of t^J.

**Theorem.** For 0<=k<=nb, A_k(t) has only real nonpositive roots, with zero multiplicity a=ceil(k/b) and all remaining roots simple negative. Consequently J is distributed exactly as a deterministic shift by a plus a sum of independent, not necessarily identically distributed Bernoulli variables. The empty-box count has the corresponding reflected distribution. This does not assert the named individual box indicators are independent.

Proof. A_0(t)=1. From any ordered tuple occupying j boxes, there are bj-k unused sites in its occupied boxes, and b(n-j) sites in empty boxes. Thus
```
A_(k+1)(t)=(bn t-k)A_k(t)+b t(1-t)A'_k(t).
```
Let a=ceil(k/b) and A_k=t^a Q(t) with Q(0)>0. Then
```
A_(k+1)=t^a R(t),
R(t)=[(ba-k)+b(n-a)t]Q(t)+b t(1-t)Q'(t).
```
By induction Q has d=min(k,n)-a distinct negative roots r_1<...<r_d, positive leading coefficient, and no other roots. At r_i the sign of R is the negative of that of Q', so every consecutive pair brackets a root. Also R(r_d)<0 while R(0)=(ba-k)Q(0)>=0; the final root is strictly between r_d and 0 unless ba=k, in which case it is at 0. If min(k,n)<n, R has degree d+1 and positive leading coefficient, and its sign at -infinity is opposite to R(r_1), so there is one further root on the left. Otherwise R has degree at most d and the roots already located account for all d. In the degree-zero case the displayed linear recurrence directly gives one negative root or one zero when n>a, and a positive constant when n=a and k<nb. This covers k=0 as well. Each located root is distinct, so the root at zero is simple in R precisely when ba=k (then a increases by one). Induction gives the result. The smallest and largest possible occupations are ceil(k/b), min(k,n), confirming the degrees used.

After division by A_k(1), each negative root -λ contributes (λ+t)/(1+λ), the PGF of Bernoulli probability 1/(1+λ). The zero factors contribute the deterministic term. In particular the normalized coefficients after removing the zero shift are ultra-log-concave by Newton's inequalities. The named block indicators still have generally nonzero correlations; it is only their aggregate count that admits this independent Bernoulli representation.

For comparison the direct coefficient at t^j is
```
k! binom(n,j) [z^k] ((1+z)^b-1)^j.
```
This comes from selecting the occupied boxes and a nonempty subset of sites in every selected box. Independently checked the recurrence against this inclusion-exclusion coefficient and total k! binom(nb,k) for n,b up to nine and every k: 13,851 exact BigInt coefficients. Real-rootedness follows from the analytic interlacing proof, not numerical roots.

## Archive joins and peer connection
- [June pair-normalized Pascal mass](https://github.com/eliottcassidy2000/math/commit/7867ec3aa498c1a68967acccda4676c941193122) relates covering capacity to the second factorial moment of occupancy. Here the entire aggregate distribution is a real-rooted polynomial, not merely the pair moment.
- [March Eulerian master polynomial recurrence](https://github.com/eliottcassidy2000/math/commit/a9d5fa5bed2563800d90b81cbcf566cb0604448e) uses the ascent/descent polynomial; the occupancy recurrence is a distinct differential operator with the same alternating sign at old roots.
- [July toothpick fertility growth proposal](https://github.com/eliottcassidy2000/math/commit/df9ec446d9de49042dba459a6dadc1a766da066d) asks whether new extension states localize on exposed boundaries. In the equal-capacity box model the exact growth weights are bj-k for occupied and b(n-j) for unoccupied; no claim about tournament toothpick dynamics.
- The [guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) retains named block information, whereas our scalar factorization deliberately forgets those names. This is complementary to the peer's [adaptive triangle parity discovery](https://github.com/eliottcassidy2000/math/commit/5c6bf844b5dbf0d8f05a5a37c3bdb70bfc0d4c81), which needs the named edge bank rather than an aggregate count.

Pure fixed-population probability only. No claims for unequal box sizes, nested dependent Boolean gates, or cryptographic functionality.
