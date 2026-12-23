# Exact minimum prime-anchor certificates for Andrica's finite prefix

Session 111/223, [pinned 000007 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000007-verified-ml-dsa/README.md). The overview's verification motif motivates a self-contained positive mathematical certificate; we study no security mechanisms or machine code.

The published [Visser record-gap audit](https://www.mdpi.com/2227-7390/6/12/289) uses proven consecutive-prime record information. Here use a different, elementary witness that never needs to certify that two named primes are consecutive. It is a sparse certificate for all omitted consecutive-prime gaps.

An anchor chain starts at 2 and consists of increasing primes p_i with sqrt(p_(i+1))-sqrt(p_i)<1. If its final anchor >=X then Andrica holds for every consecutive pair beginning at a prime <X: each such pair lies between successive anchors, and the difference in square roots is no greater than the corresponding anchor step. Conversely, if Andrica holds along all consecutive primes up to a target, one such chain exists. Verify a proposed chain using primality and the exact integer inequality (q-p-1)^2<4p for q>=p+1. No square root evaluation or checking composite gaps is needed.

**Greedy optimality:** among anchor chains beginning at a given prime, the chain repeatedly choosing the largest prime q with q<(sqrt(p)+1)^2 reaches at least as far after each step as ANY other chain of that length. If the next step doesn't exist the chain cannot be extended. Proof: the upper threshold is strictly increasing in p. Given any candidate next anchor r beyond the current greedy anchor, r is permitted by the greedy threshold if it was permitted by the smaller candidate predecessor. If r was not beyond the current greedy anchor, dominance is automatic. Induct. In particular the first greedy anchor >=X minimizes the number of hops (and named prime witnesses) in this certificate architecture. Lower bound for hops is floor(sqrt X - sqrt 2)+1.

## Conditional asymptotic compression

Assume the Cramér gap conjecture in the explicit asymptotic sense: for sufficiently large primes q, gap to next prime <=C log² q for fixed C. Start a greedy chain at or beyond its cutoff. If B=(sqrt p+1)^2, greedy q is immediately below B, and q's next prime is above B (B irrational for prime p). Hence B-q<=C log² q. The lost increment in sqrt coordinate is
 
 1-(sqrt q-sqrt p)=(B-q)/(sqrt B+sqrt q)=O(log² q/sqrt q).
 
For all sufficiently large starting p each step is at least 1/2 in root coordinate. The sum of losses before crossing sqrt X is bounded by a constant times the integral of log² y/y along y from a fixed cutoff to sqrt X, hence O(log³ X). Thus the minimal chain length from a fixed sufficiently large starting prime to X is sqrt X+O(log³ X), with the usual fixed starting coordinate absorbed into the error. Under the weaker hypothetical gap o(sqrt p), the length is (1+o(1))sqrt X. Cramér is not proved and its eventual statement does not validate a finite prefix before its cutoff. The chain demonstrates a different resource scale from enumerating all primes or record gaps, not a new global prime gap theorem.

## Exact positive certificate through ten million

[All 3187 anchors as text](https://github.com/eliottcassidy2000/math/blob/78e448099005c9343b37446a13e92296e1e1f50b/research/data/weil-andrica-greedy-anchors-1e7.txt). Every listed prime independently tested by exact trial division through its integer square root. Every adjacent pair passes the integer inequality. A sieve through 10,010,000 generated farthest-anchor choices, establishing minimality in the architecture for the targets below. Terminal anchor 10,004,341 proves all starting primes <10,000,000. Counts:

- X=100: 11 hops, terminal 101, trivial lower 9.
- X=1000: 35 hops, terminal 1033, trivial lower 31.
- X=10000: 106 hops, terminal 10009, trivial lower 99.
- X=100000: 327 hops, terminal 100393, trivial lower 315.
- X=1000000: 1016 hops, terminal 1001003, trivial lower 999.
- X=10000000: 3186 hops, terminal 10004341, trivial lower 3161.

A stand-alone verifier for the named list (cannot accidentally rely on the generator's floating point threshold):

```python
from math import isqrt
P=[int(s) for s in open("weil-andrica-greedy-anchors-1e7.txt")]
assert P[0]==2 and P[-1]>=10**7
for p in P:
    assert p>=2 and all(p%d for d in range(2,isqrt(p)+1))
for p,q in zip(P,P[1:]):
    assert q>p and (q-p-1)**2<4*p
```

Compared with 664579 primes below 10^7 (the standard sieve count, verified in the generator), this is <0.5% as many named witnesses. We do not claim this extends the published finite prefix, only that it is a small independently checkable certificate without testing consecutiveness.

## Archive roots
- [square/pronic polygon second-order law](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-crypto040-polygon-square-pronic-second-order-law.md): near equality at a square rung is a genuine second-order resource cost, here the greedy distance to (sqrt p+1)^2.
- [Erdős 935 greedy anchor forest](https://github.com/eliottcassidy2000/math/blob/main/research/erdos935-greedy-confirmation-forest-helly-sharp-anchor.md): monotonicity of the legal successor gives an exact optimal witness chain, rather than arbitrary greedy heuristics.
- [prime-gap bridge exact verification](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session243_prime_gap_bridges_20261110/constructions/verify.py): separate a concrete named checkable certificate from existential counting.
- Peer [Andrica entropy and Fourier gates](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f) need effective tail cutoffs; a prime-anchor list is another way to verify any finite prefix needed for overlap.

No new unconditional bound beyond the explicit certificate, and no claim to have proved Cramér or RH.
