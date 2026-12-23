# 000129 — carry-height and carry-parity registers: exact Mersenne/Jacobsthal spectra

Cycle 170/223. Pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000129-deniable-encryption-from-io/README.md) motivates the ordinary binary increment law: a uniformly random n-bit number shifted by one is still uniform modulo 2^n, with carry depth determined by trailing ones. We take only this elementary counting fact. Protocol, key explanations, and security arguments are outside this independent mathematics session; no claim to have audited the full source.

Let N=2^n, n≥2, f(x)=min(v₂(x),n) with f(0)=n on Z/N. Thus f(x+1) is the trailing-one count of x. Define two integral N×N symmetric registers
```
 A_xy=f(x−y),    G_xy=(−1)^f(x−y).
```
These are geometric distance/carry tables on the binary address space, not cryptographic objects. They also equal f(x XOR y), (−1)^f(x XOR y) because the first differing bit controls the valuation.

## Exact simultaneous diagonalization and Smith data

Let B_j be the equivalence matrix for agreement on the low j bits; B_n=I. Then
```
 A = Σ_(j=1)^n B_j,
 G = B_0 + 2 Σ_(j=1)^n (−1)^j B_j.
```
The constant Walsh character has eigenvalues A: N−1, G: (N+2(−1)^n)/3. A nonconstant character whose highest nonzero bit has index t (one-based) is trivial on each low-j residue class subgroup exactly for j≥t. Put r=n−t+1; its eigenvalues are
```
 A: 2^r−1,
 G: 2(−1)^n [1−(−2)^r]/3,
 multiplicity: 2^(n−r), 1≤r≤n.
```
Proof: B_j acts by 2^(n−j) if j≥t, otherwise by zero; sum the geometric series. Thus each nonconstant height channel is a literal Mersenne number, and each sign channel a signed twice-Jacobsthal number. Both matrices invertible over Q when n≥2.

For every odd prime p, the Walsh transform matrix is unimodular over Z_p (its square is N I). Therefore the odd-primary Smith valuations are exactly the valuations of the displayed integer eigenvalues, sorted into nondecreasing order. This gives every odd-primary factor, not merely the determinant. At p=2, A has odd determinant, so all its factors are units. G has all odd entries and mod-2 rank 1. Every eigenvalue of G has valuation 1: the nonconstant geometric sum is odd, and its constant numerator N±2 has valuation exactly one. Hence v₂(det G)=N, and the only possibility for its Smith exponents is
```
 0, 1 repeated N−2 times, 2.
```
Here the diagonalization itself is not invertible 2-adically; rank plus determinant, rather than a falsely unimodular Walsh argument, proves this exceptional list.

## Exact joint residue blind levels

Stack A and G as a 2N×N matrix. For odd p each Walsh channel contributes the smaller of the two eigenvalue valuations. On nonconstant level r:
- p>3: joint loss mod p iff r is even and ord_p(2)|r. Reason: if 2^r=1, the Jacobsthal numerator is 1−(−1)^r.
- p=3: joint loss iff 6|r. The Mersenne factor is divisible by 3 at even r; by LTE the Jacobsthal valuation at 3 is v₃(r).
- p=2: no joint rank loss because A is invertible.
The constant channel can be lost in both only at p=3 and n≡4 mod 6; for p>3, substituting 2^n=1 into the second numerator gives 3 or −1. At p=3, n even and 2^n+2≡0 mod9 is exactly n≡4 mod6.

Thus the signed parity observation can restore entire Mersenne channels at odd r (with the stated constant exception), but cannot restore the double-split even rung. The exact joint mod-p nullity is the sum of 2^(n−r) on these lost levels plus the exceptional constant. This is an explicit binary-depth versus odd-prime modular dictionary, separate from actual prime-gap dynamics.

## Exact replay and connections

Over n=2,...,6 and primes 2,3,5,7,11,13,17,31, modular elimination of A, G and their vertical stack reproduced the eigenvalue ranks in all 40 triples of rank comparisons. Reproduce with f(i XOR j)= trailing zeros of i XOR j (n at zero); form each matrix and reduce its rows over F_p. This confirms ranks, while the Smith proof above is symbolic.

- [March S87 modular transfer and Jacobsthal period](https://github.com/eliottcassidy2000/math/commit/3c20d141c6692688ffdfbca190b379361965bc64): order-six arithmetic here becomes the exact common blindness clock at p=3, through the denominator 3 and the even Mersenne rung.
- [March S20ew integer versus adjacency tournament metagraph read](https://github.com/eliottcassidy2000/math/commit/772130c742801f6e1e7a2ec2edd9a3216f9a9ea0): retaining integer weights gives information not present in binary adjacency. Our two observations have explicit integral Smith data and cannot in general recover each other through reduction; their joint rank is now exact.
- [December cubic norm graph Mersenne/Fermat Smith packet](https://github.com/eliottcassidy2000/math/commit/a18f5ad5be7611adb35bb93b9af01d2fcc7a16c9): separate odd-primary rational channels carry the literal exponential factors. We get a full all-channel integral spectrum in a much simpler binary graph, not a replacement for the cubic norm computation.
- [Gauss's bounded multiplicity parity/integral carry theorem](https://github.com/eliottcassidy2000/math/commit/4937fe6065b84839d8a4e7de365894bacf4c494d): parity recovery is only one digit of the independent marked polynomial tuple. In this radial model the parity observer has severe 2-primary collapse, while integer heights restore all those directions. The two register types must remain distinguished.

Next: understand which named prime-gap or Collatz marks induce this exact dyadic carry distance; the spectrum alone does not certify prime adjacency or descent. No open problem claimed solved.
