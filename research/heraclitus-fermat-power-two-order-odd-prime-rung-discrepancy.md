# Rung frequency and discrepancy at a stable odd test prime

The [complete mod-17 tree](https://github.com/eliottcassidy2000/math/blob/c6fbf48dd3ecf8109b13bf054f4853e00dc65452/research/heraclitus-fermat-odd-prime17-complete-rung-tree.md) extends to other stable split primes, and controls arbitrary consecutive intervals of Fermat indices as well as full periods.

Let p be an odd prime for which e=ord_p(2)=2^a≥8 and v_p(2^e−1)=1. Write U=(2^e−1)/p (mod p), and C=U·⟨2⟩ in F_p^×, of size e. Use the tests y²−(1+2^(2^n)) square in Z_p for n≥a. Since e≥8, p≡1 mod 8 and 2 has two roots, as in the mod-17 case.

**Frequency.** If y² is not 2 mod p, all rungs agree with the quadratic character of y²−2: their pass frequency is 0 or 1. Otherwise put t=(y²−2)/p. If its first digit is outside C, every rung fails. If the digit is in C, the limiting fraction of rungs that pass is
```
δ = p/[2e(p+1)].
```
On the eligible set this convergence is uniform in t and in the first index of any consecutive interval of length J. The pass count differs from Jδ by at most
```
e + (p−1) [1+ floor(log_p(max(1,floor(J/e))))].
```
In fact for every block of exactly e·p^k indices from any start, the discrepancy is strictly less than one. Without reference to an asymptotic p-adic density, this bounds the actual finite number of positive answers for each fixed y. Here the zero square is included, which can change at most the terminal bit.

**Finite block law.** On an eligible root-disk child, a complete block of e·p^k rungs has
```
B_k + b,  B_k = [(p−1)/2] Σ_(1≤i≤k, i odd) p^(k−i),
b in {0,1}.
```
The terminal-exception probability for Haar-uniform t in that child is p/[2(p+1)] if k is even, and 1/[2(p+1)] if k is odd. These are also exactly e·p^k δ−B_k, proving the uniform discrepancy <1. For arbitrary J divide its full e-block quotient into base-p powers; at most p−1 blocks of each exponent suffice, and the remaining fewer than e indices are bounded trivially.

## Why the full tree and the frequency agree

Normalize A_j=(2^(e·2^j)−1)/p, j=n−a. The elementary binomial valuation identity for (1+pU)^m−1 gives v_p(A_j−A_l)=v_p(2^j−2^l). It also gives order e·p^k for 2 modulo p^(k+1). Therefore in each complete block of e·p^k rungs, the residues A_j form every lift of C modulo p^(k+1), each once. In a root disk the difference is p(t−A_j). If the first differing normalized digit is i, its valuation is i+1. For odd i there are (p−1)/2 passing sibling digits, each a subtree of p^(k−i) leaves; for even i none pass. The only unclassified label is the terminal leaf, completing the block law. A root disk coordinate is measure-preserving by the unit derivative, so the last bit has the stated probability from the geometric valuation tail. Outside those two disks the ordinary character decides every rung.

For p=17 this gives e=8 and eligible-root frequency 17/288. For p=257 it gives e=16 and 257/8256. For p=641, e=64 and U mod p=553, so the frequency is 641/82176. For p=65537 it gives e=32 and 65537/4194432. The respective unit residues U are 15,255,553,65535 (direct modular checks). The assumption v_p(2^e−1)=1 is equivalent here to p² not dividing the particular earlier Fermat term 2^(e/2)+1; no universal assumption of that kind is needed. Any two adjacent rungs with n≥a already give the same all-pass set as all higher rungs together, namely the (p−3)/2 ordinary residue classes where y²−2 has positive character. On the two root disks their distinct first digits cannot both pass. These are local tests, not actual factor traces, and no statement on eventual Fermat compositeness follows.
