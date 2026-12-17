# Exactly which wedge columns recover divisor order?

Start with the [folded multiplication-zero atlas](https://github.com/eliottcassidy2000/numerology/blob/46a265188ecf8854df3a4cc3ed9f97152933acd6/papers/hardy-first-42-naturals-proof-atlas.md). In its compressed zero mask, row d and column e have entry 1 iff e divides d, where d and e are the proper nontrivial divisors of n. The physical column address for label e is n/e (or another address in its same gcd class). Keep all row types and ask which named columns are necessary to recover row order from support containment. This is independent of recovering the rank of the original square matrix.

## Unique minimum, with forced witnesses

If n has at least two prime factors, the **unique minimum among compressed column banks** consists of every prime power p^j dividing n, j>=1. The size is Ω(n), counted with multiplicity of prime factors in n, not the cardinality of its set of divisors. Indeed the selected bit p^j says precisely whether the p-exponent of a row is at least j, so the bank is sufficient coordinate by coordinate.

Conversely for each p^j use the two rows
```
d0 = n/p^(v_p(n)-j+1),   d1 = p^j.
```
Both are proper nontrivial divisors. The row d1 must fail to be contained in d0. The only possible distinguishing column is e=p^j, since any divisor of d1 not dividing d0 must have p-exponent at least j. Thus **every** valid bank must contain that column. If n=p^a is a prime power, the proper nontrivial divisor set is the chain p,...,p^(a−1); the necessary and sufficient columns are p²,...,p^(a−1), of size max(a−2,0). This is the same adjacent-row test after dropping the absent endpoints. At n=1 the compressed matrix is empty.

By complementing divisor labels, the dual order bank of rows is the set of n/p^j in the composite-prime case, and p,...,p^(a−2) in the prime-power case.

## Both small banks at once

For at least two distinct primes, keep the dual bank of rows **and** the prime-power bank of columns. For unequal prime labels p and q the entry in row n/p^j and column q^k is always one. Within a prime block it is one exactly when j+k<=v_p(n). Hence in the complementary zero-versus-one support, the bipartite graph has one connected triangular block per prime, each with v_p(n) vertices on either shore. Both axes may be unlabelled: their joint compressed read still recovers the entire exponent multiset, and thus the abstract divisor lattice by Cartesian completion. It does not recover the numerical primes from these bits alone. For instance the rank-six wedges at 24 and 42 reduce to blocks of sizes (3,1) and (1,1,1), respectively, and their individual minimum column banks have sizes four and three.

## Cost of physical erasures

If a compressed column may be backed by several distinct physical phases in the half-table, then surviving s column erasures requires exactly s+1 representatives of each forced label. Necessity repeats the critical pair; sufficiency is immediate when at least one copy remains. For a label e the available count is phi(e)/2 for e>2 and one for e=2: units modulo e pair by x -> −x, and the canonical folded representative is the one with x<=e/2. Thus a 2 or 3 factor in the mixed-prime case forces a single indispensable physical column and prevents even a one-erasure guarantee, whereas at 5·7 there are two copies for 5 and three for 7. The four-read bank at 35 therefore tolerates one erasure. If only the abstract exponent profile rather than row-order reflection is required, that is a different reconstruction target; the critical-pair lower bound is for order.

This answers the partial-bank question using named row comparisons, not a full rank computation. The selected columns are exponent tests, so this is also the multiplication-table version of a short monotone Boolean encoding of a product of chains. It is not a result about the signed wedge, nor a cross-prime chart gluing statement.
