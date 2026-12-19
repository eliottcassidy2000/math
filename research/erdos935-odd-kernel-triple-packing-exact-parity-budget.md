# Exact packing for the odd squarefree-kernel parity fence

For every k≥3, the minimum over start positions of the maximum number of disjoint consecutive triples whose product has *odd* squarefree kernel is exactly r=floor((k−2)/4). The minimum occurs arbitrarily far out. By the [six-term fence and prime-kernel classification](https://github.com/eliottcassidy2000/math/blob/17cf576dbf3ad024e2ecfbc31d5c2f447e335026/research/erdos-935-prime-kernel-exact-two-starts-and-parity-fence.md), every k-term block starting after 9800 therefore has r disjoint triples each carrying at least two distinct odd prime witnesses. Sharpness here concerns the parity selection, not the number of all triples with two odd witnesses.

## Proof

Let a(m)=v₂(m) mod 2. Among the starts 4m−2,4m−1,4m, the condition that v₂(n(n+1)(n+2)) be even is respectively a(m),1−a(m),a(m). The omitted start 4m+1 is always ineligible. Group m therefore has the middle port alone when a(m)=0 and both outer ports when a(m)=1. The ports of one group are incompatible for a disjoint packing because the starts differ by at most two.

Choose consistently leftmost ports 4m−1−a(m), or consistently rightmost ports 4m−1+a(m). With either convention consecutive choices differ by at least three. If the first start is 4m+j, use the first 4r available starts: for j=0,1,2 take the left convention in groups m+1,…,m+r, and for j=3 take the right convention in the same groups. In both cases all chosen ports lie inside the first 4r starts. This proves the lower bound.

For sharpness, write k−2=4r+s with 0≤s≤3. Start the block at 4m with a(m)=a(m+r+1)=0. There are infinitely many such m: choose odd m if r+1 is even, and odd m with m+r+1≡4 mod 8 otherwise. Group m has only its middle port, already before the block. The last group m+r+1 can contribute only its left port, which is absent. The r intermediate groups each contribute at most one triple. Exhaustive greedy packing for 1≤n≤512 and 3≤k≤41 gives the same minima.

## Marked-prime incidence consequence

If S is the set of odd primes occurring to odd valuation in the selected triples after 9800, then
$$
2r\le \sum_{p\in S}\bigl(1+\lfloor(k-1)/p\rfloor\bigr).
$$
Each selected triple needs at least two different odd primes. An odd prime can divide at most one site in any of these triples, and the triples are disjoint. If all witnesses exceed the width k, there must be at least 2r distinct witness primes. This does not prove that all witnesses exceed the width or that their odd exponents cannot cancel in the whole block's kernel. In a fixed-fraction outlier, exponent-one primes outside the fixed overlap cannot have unbounded product, so any sufficiently large odd-valuation witnesses must occur to at least the third power.

## Archive lenses

The [across-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) motivates keeping outer ports named rather than counting eligible groups. The [June tournament toolkit](https://github.com/eliottcassidy2000/math/commit/475aab8ceb4b1b809f30696f640ee25f9b924856) distinguishes the uniform certificate from an exact saturating construction. The [October clock completion](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggests retaining both boundary marks, which here are a(m) and a(m+r+1). The [October Lucas carry proof](https://github.com/eliottcassidy2000/math/commit/cea096cffb996cc8277011da0daea5bbb14f6755) illustrates why residue truncation needs explicit terminal information. None of these analogies is used as an arithmetic premise.
