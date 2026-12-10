# Erdős 51: all channel profiles share one offset on a prime-power strip

**Status:** unconditional forced-even residues on a nontrivial odd family; Erdős 51 remains open. Combines the [fixed-odd-part profile formula](https://github.com/eliottcassidy2000/math/commit/9779092e3e0eda6fc2612a254cc7cd86a134a13c) and the [depth-seven prime seed](erdos50_weighted_tangents_20261207/OTHER-TARGETS.md).

Fix the certified prime $q=112847022209165612843$. For **every** $m\ge1$ such that $2^k q^m$ is eventually a totient, every odd preimage has exponent
$$
k\bmod128\ \in\ m+\{0,1,\ldots,31\}\pmod {128}.
$$
In particular at least 75% of the exponents are unconditionally forced even, with no finiteness assumptions on any channel or on Fermat primes. The strip is nonempty for $m=1,4,5,6,9,10$, certified below. At $m=5$ there are at least two different feasible profiles, so the collapse is not a singleton-profile argument.

## Why the offset no longer depends on the profile

If an odd prime occurs at power at least two, it must be $q$, since its prime power contributes the prime itself to the odd budget. But $q-1$ is not a power of two and its odd part is less than $q$, so even $q$ cannot occur. All other prime factors are either distinct Fermat primes or distinct primes $1+q^s2^j$ with $s\ge1$ and $\sum s=m$.

Use the same seven primes $f_i\mid 2^{2^i}+1$ as in the seed, for $0\le i\le6$. We have $2q\equiv1\pmod {f_i}$. If $j\not\equiv s\pmod {128}$, then for $i=v_2(j-s)<7$,
$$
q^s2^j\equiv 2^{j-s}\equiv-1\pmod {f_i}.
$$
Hence $1+q^s 2^j$ has proper divisor $f_i$ and cannot be prime. Conversely the argument does not assert primality for the surviving exponents. Summing the necessary $j\equiv s$ gives the **same offset $m$** for every profile, irrespective of the number or sizes of its channel primes. The Fermat primes can only contribute one copy of each bit. Bits 5 and 6 are absent because those two Fermat numbers are composite; bits at higher positions vanish mod 128. This proves the claim.

## Consequence for least inverses

Write $R_k=L(2^kq^m)/(2^kq^m)$ and let $B_m$ be the infimum of the cost $\prod_p p/(p-1)$ over actual non-Fermat channel configurations of weight $m$. The best even inverse ratio tends to $2B_m$: singleton Fermat factors can be removed from even preimages, and any fixed channel configuration can be padded by powers of two. The forced-even residues therefore give the exact limsup $2B_m$. The profile formula in the source still applies to the liminf.

For $1\le m\le q$, convergence holds precisely when the Fermat primes are finite **and** no feasible profile can use an infinite channel. Indeed, these two finiteness conditions bound every odd preimage exponent, making the ratio eventually constant. If a feasible channel is infinite, fix the other slots and take a prime in that channel to infinity. If Fermat primes are infinite, instead append one of them to any fixed feasible channel configuration. Either case gives an unbounded sequence of odd exponents with limiting cost at most $(1+1/(2q))^m\le e^{1/2}<2\le 2B_m$, since each non-Fermat factor is greater than $2q$. This shows nonconvergence, not unbounded ratios.

## Finite certificate

The primes $1+q^s2^j$ for $(s,j)=(1,1),(4,4),(5,389)$ have completely factored predecessors. The three distinct primes give all nonempty subset sums of $\{1,4,5\}$; both the singleton $\{5\}$ and the set $\{1,4\}$ give odd part $q^5$. Run the original [seed certificate](erdos50_weighted_tangents_20261207/verify-erdos51.py) for $q$, then this extra certificate. For each prime divisor $\ell$ of $P-1$, the witness shows every prime divisor of $P$ is 1 mod $\ell^{v_\ell(P-1)}$, by the order test. Together these force $P$ prime. The modular loop verifies the constituent obstruction independent of the chosen seed primes' exponents.

```python
from math import gcd
q = 112847022209165612843
factors = [3, 5, 17, 257, 65537, 641, 274177]
for s, j, w2, wq in [[1,1,5,2],[4,4,3,2],[5,389,3,2]]:
    P = 1 + (q**s << j)
    for ell, w in ((2, w2), (q, wq)):
        assert pow(w, P-1, P) == 1
        assert gcd(pow(w, (P-1)//ell, P)-1, P) == 1

for s in range(128):
    for j in range(128):
        assert any((1 + pow(q, s, f)*pow(2, j, f)) % f == 0
                   for f in factors) == (j != s)
print("3 primes and 16,384 channel residues verified")
```
