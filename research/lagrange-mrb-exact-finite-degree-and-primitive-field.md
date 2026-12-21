# The MRB degree clock has a sharp seventeen-step run

Burns and Tran study [finite irrationality](https://www.journals.latticescipub.com/index.php/ijam/article/view/1307). Start with the archive's [exact finite field and degree](../05-knowledge/results/mrb_exact_partial_sum_degree_20261210.md) and the [normal-closure wrap](https://github.com/eliottcassidy2000/math/blob/265b23922a825f531080a9ee16f57058c1a4d483/research/shannon-mrb-full-normal-closure-dyadic-four-phase-wrap.md). These use the same finite positive nth roots that Burns [views as hypercube edges](https://marvinrayburns.com/ThegeometryV11.pdf). The new result here concerns when the finite field genuinely grows as the labels arrive. It is not about rationality of the limit, convergence speed, or the analytic residue A(8).

Write (D_n=[\mathbb Q(S_n):\mathbb Q]) for the degree of the nth signed MRB sum. Call n a jump when (D_n>D_{n-1}). The archived field identity implies nesting, so a plateau also means the field itself has not changed.

## Exact ratio rule

The archived formula writes the degree as a product over denominator primes p. Its p-exponent at N is
```
max_{1<=e, p^e<=N} (e-v_p(e)) + sum_{j>=1} #{q prime: q!=p, p^j q<=N}.
```
Consequently:
- At n=pq with distinct primes, the ratio is pq. At n=p^j q with j>=2 and q!=p prime, it is p.
- At n=p^e, it is 1 if p divides e, p² if e>1 and e=1 mod p, and p otherwise. Indeed the running maximum at e is e−1 if p divides e, and e otherwise. The correction is only a one-step delay followed by a double jump.
- At all other inputs the ratio is 1. In particular, every multiple of 30 is a plateau.

## Sharp run bound

**There are never 18 consecutive jumps. Seventeen occur at all indices 43 through 59.**

Between consecutive multiples of 30 an interval of jumps has length at most 29. Suppose it contains 18 or more consecutive jumps. It must contain a multiple of 12 and a multiple of 18. By the ratio rule an active multiple of 12 is (6\cdot2^A) with (A\ge1), and an active multiple of 18 is (6\cdot3^B) with (B\ge1). They cannot coincide. Their difference is at most 28, so the two powers differ by at most 4. The difference is odd and cannot be ±3 modulo 3, leaving only ±1.

For (A\ge3), (2^A-3^B=1) is impossible modulo 8. Also (3^B-2^A=1) implies that B is even by reduction modulo 8. Then (3^{B/2}-1) and (3^{B/2}+1) are powers of two differing by two, so they must be 2 and 4. With the direct cases A=1,2, the only active multiple pairs are (12,18), (24,18), and (48,54).

An 18-run would therefore lie in 1..29 or 31..59. The plateaus at 4,16,27 split the first block into runs of at most 11. The plateaus at 36,42 split the second into runs of at most 17. Finally all integers 43..59 pass the ratio rule (49=7² passes the pure-power test; explicitly the composite non-prime-power entries are 44,45,46,48,50,51,52,54,55,56,57,58). Thus 17 is attained. No asymptotic assumption on primes is used.

The 12/18 obstruction is a two-rail comparison in actual integer addresses, rather than a statistical claim about the leading growth of the degree. The first dyadic double jump is at 8, also the already-known start of the nonsplit normal closure. This identifies the finite radical field's growth event at that threshold; it does not identify either effect with Burns's distinguished reciprocal residue.
