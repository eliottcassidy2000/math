# Sparse XOR steps always leave prime seams at large width

Let q=2^n, label rows x+1 for 0≤x<q, and let an odd n-bit mask d pair x with x XOR d. The result applies unchanged after restricting or permuting the labels in A203069 order, provided these are exactly the q labels 1,…,q. It concerns prime sums, not positional bandwidth.

Let S be the support of d, let B be the support above bit zero of d+2, and put R=(S+1)∪B inside {1,…,n}. For Bourgain's absolute constant c>0, if |R|<c(n+1) then, uniformly as n tends to infinity, this single step contributes at least
    (1+o(1)) 2^{n+1−|R|}/log(2^{n+1})
distinct prime-sum records at difference d (and at least this many actual unordered pairs). In particular every parity-crossing displacement in a perfect XOR seam has weight ≥(c(n+1)−1)/2 for all sufficiently large n. This constrains how many bit sites a step must use, independently of where those sites are; it does not improve the earlier power lower bound for positional bandwidth.

## Proof: retain a carry-free subcube inside every sparse step

The endpoint sum is d+2+2(x AND (NOT d)). For a selected family of pairs, choose the endpoint with all S bits zero. This selects one representative pair per attainable sum, not every pair. The other choices on S yield 2^(|S|−1) unordered pairs for each distinct sum. Its free bits are exactly the complement of S, and its partner is obtained by inserting d. Thus each choice of the free endpoint bits specifies one unordered pair, and different choices give different sums.

Discard those free endpoint bits j for which j+1∈B, by setting them zero. The addition of 2x to d+2 is now carry-free. The resulting sums are exactly the odd (n+1)-bit cube with every bit i in R fixed to the i-th bit of d+2. The remaining bits are arbitrary. Apply [Bourgain, Prescribing the binary digits of the primes, II](https://arxiv.org/abs/1307.0398), theorem in §1. Since adding 2 adds at most one active bit, |R|≤2|S|+1. This proves the claim.

The construction fixing a mask with a long string of ones lies outside the sparse-digit range, as it should. In a whole XOR kernel, even one sparse odd word prevents all opposite-parity repairs from passing the odd-composite rule. The conclusion therefore also rules out generators or changes of basis that make an odd word use only o(n) bits.

The frozen cost is in fact exactly |R|=w(d)+ρ(d)−1, where ρ counts runs of consecutive 1 bits. Without the +2 adjustment, bits of d beyond bit zero that are not in S+1 are precisely starts of noninitial runs. Adding 2 only changes the carry chain beginning at bit one: the removed ones already belonged to S+1, and the inserted one does too (its predecessor belongs to the initial run). The starts outside the initial run are unchanged. Thus at equal Hamming weight a more fragmented address pays a larger digit budget in this particular cube.

## A literal-pair barrier for two near-complement padding directions

Restoring the multiplicity yields an explicit normalized lower bound for the single odd difference d:
    unordered prime-sum pairs at d ≥ (1+o(1)) 2^(1−ρ(d)) q/log(2q),
whenever w(d)+ρ(d)−1 < c(n+1). Here ρ is the number of one-runs. The pinning cost in the prime *records* is largely refunded by the pair multiplicity; only the run count remains in this lower bound.

In particular one cannot add **two independent near-complement, bounded-run padding directions for free**. Precisely, let U be a fixed parity-crossing low-bit kernel. Suppose two even padding directions e₁,e₂ are independent modulo U, each misses only o(n) of the high bit positions, and each has O(1) one-runs. For any fixed odd a∈U, the new odd word d=a XOR e₁ XOR e₂ has weight o(n) because the two near-complements cancel. It has O(1) runs, since the number of transitions in an XOR is bounded by the sum of the input transition counts. Therefore this one new word alone costs Ω(q/log q) unordered prime-sum pairs. The result allows arbitrary bit locations and does not require the missed bits to form a single interval. It explains why repeating the [one-free-rank padding](https://github.com/eliottcassidy2000/math/commit/1c5aa23248416db9f04724ace68b6a29e0e7dcac) with another almost-full direction cannot give the general exact-rank frontier through bounded-run masks. The argument leaves fragmented or less dense padding open.
