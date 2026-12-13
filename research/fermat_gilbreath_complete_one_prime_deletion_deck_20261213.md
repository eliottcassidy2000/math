# A complete one-prime-deletion deck can miss the Gilbreath height

Start with the terminal parity shelf and the [marked K4 height guard](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md). The new test keeps the **entire ordered vector of exact integer apices** obtained by deleting each interior prime once. It also keeps the original apex parity, both endpoints, and the fact that every prefix shelf merges. These data still do not decide whether the original apex is binary.

## Exact obstruction on anchored prime subsequences

```
position j          0  1  2   3   4   5   6   7   8   9
safe primes         3  5  7  11  17  29  37  43  47  53
unsafe primes       3  5  7  11  17  29  41  43  47  53
deletion apex          1  1   1   1   5   1   1   1   (both lists)

safe half-gaps           1 1 2 3 6 4 3 2 3
unsafe half-gaps         1 1 2 3 6 6 1 2 3
safe prefix apices       1 0 1 1 1 0 0 0 0
unsafe prefix apices     1 0 1 1 1 0 0 0 2
safe prefix merge ticks  0 0 1 1 4 3 2 3 1
unsafe merge ticks       0 0 1 1 4 3 0 1 1
safe final right edge    3 1 0 0 1 0 0 0 0
unsafe final right edge  3 1 0 4 3 2 2 2 2
```

In both final prefixes, the entire shelf {1,3} merges at tick 1 to the same height 1, and reaches 0 at tick 2. At tick 3 the safe path remains at 0 and the unsafe path jumps to 4. Even the *whole parity trace on this final edge* agrees until the first jump, since both 0 and 4 are even (later parity does not have to agree). If a proposed invariant uses the exact deletion deck to reject a later bad jump, this pair falsifies that inference, not the conjecture. The hypotheses do not record the **earlier** merge times, which differ, nor the prime labels or the occupation of skipped sites. Neither full list is consecutive.

For replay, start with an empty right edge d; for each half-gap g, set e[0]=g and e[t+1]=abs(e[t]-d[t]), then replace d by e. For the merge ticks, start parallel copies at g mod 2, g mod 2 + 2, ..., g and take the first tick where all copies agree. Repeat the ordinary right-edge recursion after deleting each eligible prime in order. These instructions reproduce every entry above directly.

## Exact parity information in the deletion deck at any size

Let q_i=(p_i-3)/2, or use arbitrary increasing integer coordinates q_0,...,q_M, with M≥2. Let g_i=q_(i+1)-q_i. Over F₂ the original apex A is the Pascal pairing with the gaps: A=sum binom(M-1,i) g_i. Equivalently it is the Pascal pairing of row M with the q_i, by one application of Pascal's identity. Let B_j be the parity of the apex after deleting q_j, for 1≤j≤M-1.

Between deletion j and deletion j+1, the renumbered vertex rows differ in exactly slot j, where q_j and q_(j+1) are interchangeable. Thus
```
B_j XOR B_(j+1) = binom(M-1,j) g_j   (mod 2),   1≤j≤M-2.
```
Each active difference is a [marked K4](https://github.com/eliottcassidy2000/math/blob/f5ae51392ffee679d407304ddf2339e3ca6b5a98/05-knowledge/results/glued_xor_20260921_tournaments.md) with ordered vertex bits q_j and q_(j+1), and inactive slots are not probes. This identity is a statement about the marked diagonals, not a read of unsigned or unrooted tournament type.

Put n=M-1 and S={i: i is a bitwise submask of n}. Indeed (1+x)^n=product over set bits b of (1+x^(2^b)) in F₂. The independent adjacent differences recover precisely the gap parities at S minus {0,n}; the initial B_1 has coefficient 1 on g_0, absent from the differences. The rank is therefore |S|-1=2^popcount(n)-1. The endpoint terms in every deletion parity have equal coefficients on g_0 and g_n. More precisely
```
B_1 = g_0 + sum_(i=1)^n binom(n-1,i-1) g_i .
```
For n odd the active summands here are exactly the odd elements of S. Thus M even implies
```
A = B_1 XOR sum_(i in S with i>0 even) (B_i XOR B_(i+1)).
```
Those even i are all interior since n is odd. For n even (M odd), the local endpoint-preserving edit g_0→g_0+1, g_1→g_1−1 (choose g_1≥2) preserves every B_j and reverses A: the edit cancels in B_1 and g_1 is an inactive difference. So the original parity adds exactly one independent bit in this case. For prime labels the two alternative starting segments (3,5,11) and (3,7,11) realize the edit, and any identical prime tail of the proper length preserves the parity collision. Exhaustive binary-row replay over widths 2 through 12 verified 8,188 inputs and both ranks.

## Boundary of the proposed transport

The arithmetic deck theorem is finite and uses no distribution hypothesis. The anchored collision is stronger than one isolated bad subsequence: the full integer read bank agrees, the terminal join occurs at the same tick and height, and the original parity agrees. It does not contradict [good-block analysis](https://arxiv.org/html/2607.08712v1#S5.SS3), which uses information about contiguous blocks and their entrance. The next relevant mark is a contiguous interval's exact low-driver credit after a hot contact, or the actual occupancies of primes missing from the subsequence; a readout of all one-deletion apices is not a substitute. This is a toy descent distinction (agreement of lifts versus bounds), not a construction of an absolute shtuka.

Related independent tests: [exact post-merge cooling and bounded backward branches](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md), [reinsertion not monotone even at fixed parity](https://github.com/eliottcassidy2000/math/blob/adbed4fba5a3cff894be73b42ed923cfb30e806b/research/hardy_gilbreath_reinsertion_same_parity_breaks_merged_apex_20261213.md), and [four omissions suffice for a first post-merge failure](https://github.com/eliottcassidy2000/math/blob/e200ff1bc1571dc48f6d3cdd71312334ca671792/research/gilbreath-prime-omission-frontier-for-terminal-shelf-merging.md). This result compares *equal-length* marked histories and matches every deletion apex, rather than claiming optimal omitted-prime count.
