# Prime-power tournament clocks: exactly which arithmetic frames collapse

This generalizes [the period-five digit collapse](./first-25-tournament-frames-collapse-by-digit-wise-relabeling.md) and sharpens [the multiplier frame count](./first-25-cyclic-class-clocks-exact-tournament-frame-cost.md). At prime powers there is an exact distinction between a common arithmetic multiplier and independent digit relabelings. The proof counts all unmarked isomorphisms, not just known multiplier equivalences.

Let p be odd, r=v₂(p−1), L=2^(2^(r−1)), and orient differences on Z/p^a invariantly under the maximal permitted odd multiplier subgroup. Then

| observer | number of classes |
|---|---:|
| fixed labels | L^a |
| common arithmetic multiplier | L^a / 2^r |
| unmarked tournament isomorphism | (L / 2^r)^a |

In particular 25 has 16 labelled rules, four common-multiplier frames and one unmarked tournament, as observed. The same collapse to one unmarked type holds for powers of all odd primes through 25 except **17**. At 17 there are already sixteen distinct unmarked types at the prime level, and powers of 17 have 16^a.

## Digit factorization

The odd multipliers contain the whole kernel of reduction mod p. Consequently the orbit of a difference is determined by its valuation and its first nonzero digit up to the odd subgroup H₀ of F_p^×. At each valuation there are L possible orientations, independent from the other valuations. Order the base-p digits low-first. An edge is decided exactly by the first digit at which its endpoints differ, using that valuation's prime-level tournament. This is a lexicographic product of a prime-level tournament at each digit. A common multiplier acts through the same mod-p multiplier at all digits; its stabilizer is exactly H₀ in that quotient, giving the common-frame count.

## Why unmarked arrows recover all the layers

At prime order all isomorphisms between Cayley tournaments are equivalent to an affine one after composition with an automorphism of the target. Indeed the canonical translation groups are Sylow p-subgroups of the respective automorphism groups: even S_p has p-part of order p. Transport one by the isomorphism and use Sylow conjugacy inside the target, then the adjusted map normalizes the translations. The normalizer consists of affine maps, by evaluating conjugation on the translation by one. So the prime-level multiplier count L/2^r is the actual unmarked count.

Each of these prime-level tournaments is strongly connected, as any selected nonzero difference generates a directed p-cycle. It also has no nontrivial modules (a module is a set seen uniformly by every outside vertex). To see this, two overlapping modules have union a module; if two distinct maximal proper modules overlapped, their union would be the whole tournament. Their two differences and intersection would then be ordered uniformly, contradicting strong connectivity. Thus maximal proper modules partition the vertices. Translations act transitively on the partition, its block size divides p, and all blocks are singletons.

Now in the lexicographic product, each first-digit block is a module. A maximal proper module cannot partially overlap a digit block: their union would be larger and proper, or would be the whole in a strongly connected tournament. A maximal proper module that contains multiple digit blocks would give a nontrivial module in the prime-level quotient, so the maximal proper modules are exactly the first-digit blocks. The product stays strongly connected because its top factor is strong. The same reasoning recovers all lower blocks recursively. Thus the list of unmarked prime-level types in digit order is a complete graph invariant. One may relabel digits independently; conversely no isomorphism can change that list. This proves the last count.

The distinction is genuinely arithmetic: recovering layers from arrows does not recover the condition that every layer use the *same* multiplier, the condition retained by the marked Frobenius transport.
