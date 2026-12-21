# A reset-free fold-block summary: total driver mass and worst unpaid suffix

Following [the identical-predecessor obstruction](cauchy-gilbreath-fixed-small-predecessor-and-unbounded-silent-edge.md), the entering height must be measured or bounded separately. The [quotient collar](erdos-gilbreath-silent-driver-quotient-cooling-exact-test.md) then suggests checking integer driver mass rather than waiting for binary reset. There is an exact two-scalar summary of any driver block in the large-input regime. Its update needs no sign bits and composes across shared cuts.

For nonnegative integer drivers b₁,…,bₙ define S=Σbᵢ and δ=max(0, max_i[bᵢ−Σ_(j>i)bⱼ]). Apply x↦|x−bᵢ| in listed order. For any integer H≥S, the image of **all** integers in [0,H] is exactly
```
[0, max(H−S, δ)].
```
In particular [0,S+1] is entirely sent into {0,1} iff δ≤1. No starting interval [0,H] with H>S+1 can be universally good because H itself then finishes at H−S>1. For a smaller known cap B≤S+1, δ≤1 is sufficient but need not be necessary.

## Proof and block law

Before driver i, the running image contains [0,H−Σ_(j<i)bⱼ], a range long enough to contain bᵢ. Therefore its exact interval image again starts at zero, and its upper endpoint updates by U↦max(bᵢ,U−bᵢ). Exactness on the integers follows since a fold has unit increments between successive inputs and attains both extrema. Unrolling proves the formula. A block consisting of a single driver b has summary (b,b), and concatenation is
```
(S_A,δ_A) ∘ (S_B,δ_B) =
(S_A+S_B, max(δ_B,δ_A−S_B)).
```
So one block pays down a previous block's deficit by its total mass, while introducing its own deficit. For blocks of positive mass, two summaries commute iff their deficits agree. If δ_A≥δ_B then AB has deficit at most BA, since both terms of AB are ≤δ_A and BA has δ_A as a term. By adjacent exchanges and monotonicity in the deficit argument, ordering blocks by nonincreasing deficit minimizes the final deficit among all permutations of those blocks. This is a design rule for synthetic or configurable blocks, not permission to reorder the actual prime drivers.

A useful coarse reading is total and maximum per block, without internal order. The sharp worst-case deficit from those reads is obtained by substituting the block maximum for δ in the composition formula: put the maximum driver last in each block to attain it simultaneously. If these summaries still pass, the missing internal order cannot spoil the certificate. Also, appending unit drivers to an exact block requires precisely max(0,δ−1) unit drivers to make the success interval full up to the new total plus one. Applied after dividing common multiples, the same algebra prices arbitrary-height quotient blocks before any binary regime. The centered remainder and final parity checks from the quotient collar still have to pass.

## Million-gap first-hit check, not a permanent wall certificate

On the million-gap panel from 3 through 16,290,089, use the measured top cap 77 as a bound on the arriving half-gap. Follow each endpoint with the **actual integer drivers**, not with their parity alone. For each endpoint j compare the first depth at which the exact image of [0,77] lies in {0,1} with the first depth certified by S≥76 and δ≤1.

At every j≥153 both tests hit; the largest first-hit length on the panel is **198** for both, first at zero-based endpoint j=257,219. Both tests miss exactly 133 available early endpoints (j≥1), last j=152. The exact interval test is earlier at 41,533 endpoints, by as much as 109 folds (j=983,020); so this two-scalar test is not pointwise optimal. The comparison scanned through 400 rows. The finite result is a **first hit**, not a claim that the image stays in {0,1}: a later driver larger than one can break the bound. For the full wall one needs suitable suffix data or a validated continuation after the hit. It uses neither a binary reset nor a parity correction to get that first hit, but reads actual integer driver values and does not replace the cheaper parity-only certificates.

Replay: sieve the primes through 16,290,089, form the 1,048,576 half-gaps starting at prime 3, and iterate the absolute difference rows in place. At depth r and endpoint j>r the driver is the value at column j−1−r before advancing the row. Initialize S=δ=0 and (l,u)=(0,77) at every endpoint. For each driver b apply
```
S += b; δ = max(b,δ−b);
(l,u) = (max(0,l−b,b−u), max(|l−b|,|u−b|)).
```
Record the first r+1 passing each test. Interval propagation uses simultaneous assignment. This needs only the current triangle row and O(N) endpoint registers.
