# Phase-locking the odd-only comparator chain shortens the finite horizon tower (2026-12-25)

Continuation of [odd-only unbounded-horizon reversal](https://github.com/eliottcassidy2000/math/commit/a5d7e19c25941965a94799fd43b830d8158850e7) and Hadamard's explicit finite chain bound. We remove the factor six from the pigeonhole depth by prescribing every chain site's binary length modulo six. This gives an explicit tower with N rather than 6N layers. It still is not a single exponential in N, nor an obstruction at H=1 in general.

## Phase lock lemma

Given positive odd z>=5 prime to 3, let ell=ell_2(z) and choose any target length phase h mod6. Choose k from K,...,K+12 where K=2(ell+4). Put alpha_k=z(2/3)^k and q_k=floor(log2 alpha_k). As k advances by one, q decreases by zero or one. Over 12 advances q drops by at least 7 since 12 log2(3/2)>7. Hence every residue modulo6 occurs among those q_k.

Require 2^j z≡-1 mod3^(k+1). For k>=2 the admissible j form one class modulo 2*3^k; its residue mod6 is fixed by z modulo9, independently of k. Call it j0. Select k with q_k≡h-j0-1 mod6. Then take the smallest positive admissible j>=3k+10. Define
```
y = 2^k(2^j z+1)/3^k-1 = 2^j alpha_k+(2/3)^k-1.
```
We have ell_2(y)=j+q_k+1 exactly. To verify the floor is stable: alpha_k cannot equal a power of two since z is prime to 3; alpha_k-2^q_k is at least 1/(3^k * 2^max(0,-q_k)). Also q_k>=-k, since z>=1 and 2/3>1/2. Thus 2^j(alpha_k-2^q_k)>1 for j>=3k+10, enough to absorb the negative correction. The upper endpoint is automatic since the correction is negative. In particular ell_2(y)≡h mod6.

The same choice gives y>z (j>=3k+10) and J-ell_2(y)>=4, with J=j+1. Indeed the earlier gap bound is k log2(3/2)-log2(z+1) >= k/2-ell >=4. Also
```
k <= 2ell+20,
ell(y) <= j+ell <= 2*3^k+3k+9+ell
       <= 2*3^(2ell+20)+7ell+69.
```
All y remain odd and prime to 3 and reach z in k accelerated odd departures. The length phase can thus be fixed at every link of the inverse chain without paying a new exponential layer.

## Explicit finite-state horizon

Start at any fixed y0>=5 in the chosen halted basin, L0=ell(y0), and at each step use the phase h=ell(y0) mod6. Let
```
L_(a+1)=2*3^(2L_a+20)+7L_a+69,
B_a=2L_a+20.
```
Construct just N+1 chain sites. All have identical length phase. A deterministic N-state comparator must repeat a prefix state at some i<r<=N. The alternating-prefix transfer from the odd-only theorem is then valid automatically modulo6, and the shifted precursor is positive and prime to 3.

If R accepts every actual accelerated odd pair of length <=1+sum_{a=0}^{N-1}B_a, both transferred and original directed comparisons are accepted, giving an actual odd-only two-cycle. This replaces the previous 6N-layer bound by N layers.

If a longer spurious cycle suffices, the forward leg need not be accepted as a whole: it is a literal sequence of one-step accelerated odd edges. The reverse transfer costs at most 1+sum_{a=0}^{r-2} k_a, so the uniform horizon may instead be
```
Hcycle_N = 1 + sum_{a=0}^{N-2} B_a.
```
Thus one less tower layer suffices for a cycle instead of a two-cycle. The path's intermediate odd values strictly increase, so the cycle can be simple. For N=1 the sum is empty and Hcycle=1; for general N this does not establish a fixed universal horizon.

The phase-lock ingredient works because the bitlength of the odd inverse is controlled by the integer part of an irrational logarithm while its modulo-six 3-adic exponent class is already frozen. It is a small exact Archimedean/3-adic gluing mechanism, not a claim that the entire arithmetic orbit can be recovered from these two readouts.

## Archive and next obstacle

- [Partial-bit ranking](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915) and [first-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): carry phase and actual duration remain separate.
- [Odd/even run-pair theorem](https://github.com/eliottcassidy2000/each-problem/commit/7abf1dea43f07970c4ebdb6246525fa751564ecc): earlier even padding yields much stronger constant-horizon bounds, but only on mixed-domain vertices.

A single-exponential state-dependent bound would require a new chain geometry: in this proof k must pay the preceding site's logarithmic height, and the first allowed j is only bounded by a residue-class modulus 2*3^k. Locking the phase removes layers but does not remove that arithmetic cost.
