# Reading a shell-locked tournament metric fiber with faults

The [block concatenation theorem](https://github.com/eliottcassidy2000/math/blob/aeccca141ecda3b2874dc81aa0ef8b3f65c5dccf/research/circulant-tournament-packet-block-concatenation-hidden-fibers.md) constructs circulant tournament simplex metric fibers that are products of independent whole-block reversals. Take a fixed labelled metric fiber of that kind. Assume each variable block has at least 2e+s+1 distinct physical arc positions, each read at most once, with at most e wrong answers and s identified erasures. The adversary can spend its budget anywhere, not once per shell.

**Exact budgets for full recovery of b block signs:**
```
fixed:     b(2e+s+1)
adaptive:  b(e+1)+e+s
```
These are arc reads on the known labelled simplex, not arbitrary parity questions or an instruction to compute the fiber itself. In the 81-vertex four-chart construction b=2: one wrong arc takes six fixed reads but five adaptive reads. A single erased arc costs four fixed reads or three adaptive reads.

Each variable arc is in one physical block of the concatenation; relative to a known reference it reads only that block's reversal bit. The other arcs are constant reads and give no help. Thus two hypotheses differing in one bit differ on exactly that block's read positions. Fixed recovery requires distance at least 2e+s+1 separately in each block; a per-block bank of that size attains it. A block with fewer than 2e+s+1 physical positions makes recovery impossible even from the full set.

**Adaptive upper bound, with a transferable certificate.** Read the blocks in sequence. Before starting a block, let L be the sum of the minority counts in already settled blocks. Every transcript consistent with those settled signs has exactly that many un-erased wrong answers there, so at most e−L lies remain. In the current block read until either value has been reported e−L+1 times (erasures do not count). That value is forced. If m_i are the minority counts at stopping in the b blocks, the total number of nonerased reads is exactly
```
Σ_i(e−L_i+1+m_i) ≤ b(e+1)+Σ_i m_i ≤ b(e+1)+e.
```
Add at most s erasures. The capacity assumption makes the process possible even if all residual faults are in the same block. This is not a repeated physical read: use different arc positions in the same block.

**Adaptive lower bound.** Follow the clean all-zero transcript until just before the last block reaches e+1 reads. Along that transcript no block can be certified after e or fewer reads, since its entire visible pattern could be lies. At this point each other block has at least e+1 zero reads and the remaining block has e. Spend the s erasures on the following queries. Then answer zero everywhere else and answer one on the next e queries to the last block. Until another nonerased query to that last block, both of its signs are possible: one has e lies in the zero answers and the other has e lies in the one answers. This forces at least (b−1)(e+1)+(2e+1)+s reads. The lower bound covers arbitrary interleaving, not merely the sequential upper-bound strategy.

The product statement is a geometric condition: if independently reversing overlapping Fourier packets did not give a product fiber with disjoint supports, an arc would not necessarily isolate a single block bit. The exact budgets transfer only after proving the one-block observation law. They do not construct or classify unmarked Mondrian board geometry.

**Nonconsecutive shells also qualify.** The [full shell-partition theorem](https://github.com/eliottcassidy2000/math/blob/9819539fe17e169a142c02b88c7c46d1c34aa4b5/research/circulant-tournament-prime-power-shell-partition-census.md) proves that an arc whose difference has valuation j−1 reads exactly its birth level j's component bit, even for an interleaved partition. The preceding budgets thus apply to every such labelled circulant metric fiber, not just concatenations; the applicable capacity at a component C is the number of distinct unoriented pairs with birth in C, namely (p^e/2) sum_(j∈C) (p−1)p^(e−j). Hence the 2,916 four-chart fibers at 81 with partition {1,3}|{2,4} have the same six fixed versus five adaptive budget for a single erroneous read, without assuming their Chan–Pak counts match.
