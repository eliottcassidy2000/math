# The signed Collatz squares overlap fully across the opposite chart, not along the orbit

## The two marked rails and the zero seam

Use a sheet sign (s=+1,-1). At magnitude (n>0), the only outgoing edge on sheet (s) is to (T_s(n)=n/2) for even (n), and (3n+s) for odd (n). At each magnitude hang the two squares of sizes (4n+1) and (4n-1); distinguish a chart used to view a vertex from the sheet that actually supplies its outgoing edge. Attach the two rails to the same marked zero with the one-cell size-one table (and a loop if zero is included as a vertex). Cross-chart identifications below are chart overlays, not extra edges, and do not change any positive orbit.

The minus edge labels (4n-1) give (3,7,11,15,…) and the arrows (1→2,2→1,3→8,4→2). The positive cycle (1→4→2→1) reads (5,17,9) in its own (1 mod 4) chart and (3,15,7) in the opposite (3 mod 4) chart. So both readings can be displayed on the positive cycle, but the latter cannot simultaneously be exclusive global edge labels on both rails. This separates the arc identity from its square views. The positive cycle is the known one, not a classification of positive cycles.

## The exact threefold wrap

Take the source square size (m=4n+s), let (y=T_s(n)), and let (m_t'=4y+t) be the target chart of sign (t ∈ {s,−s}). Direct substitution gives

| step | same chart | crossed chart |
|---|---|---|
| (n) even | (2m_s'=m+s) | (2m_{-s}'=m-3s) |
| (n) odd | (m_s'=3m+2s) | (m_{-s}'=3m) |

Thus consecutive sizes on the same rail are always coprime, and crossing the chart on an even step gives common quotient of size only (gcd(m,3)). In contrast, every odd step allows the **entire source square to be recovered from the crossed target square** by reduction modulo (m); every ordered source cell has exactly nine ordered target cells above it. The largest common unital ring quotient of two tables is modulo their gcd: the image of 1 generates any quotient, and its characteristic must divide both sizes.

The same-chart squares do have literal overlap. With row and column labels aligned as integers (0 ≤ i,j<a=min(m,m_s')), their marked values agree exactly when (ij<a): equality of remainders (r) forces (ij-r) to be a multiple of the product of the coprime moduli, and (0 ≤ ij-r<mm_s'). This maximal aligned patch has
```
2a − 1 + Σ_{i=1}^{a−1} floor((a−1)/i)
```
cells (zero row and column plus the divisor staircase). It contains no genuine wrap. For the crossed odd step there is a different geometry: write the two inputs as (i+am,j+bm) with (a,b ∈ {0,1,2}), and (ij=r+qm), (0 ≤ r<m). The lifted output is (r+m[q+ib+ja+mab]_3). This gives a literal nine-panel layout with the same base address in each panel and an explicit wrap digit; forgetting the digit glues all nine.

## When can one choose a single sheet for the whole multiplication square?

For odd (m>1), the reduction from modulo (3m) to modulo (m) has a multiplicative section fixing 0 and 1 **if and only if (9 ∤ m)**. This is a choice of just one lifted vertex per old vertex that is consistent on every multiplication cell, not just cellwise feasibility.

* If (3 ∤ m), write the target as the CRT product with (F₃). Keep the source coordinate and use the indicator of being a unit for the new coordinate. The indicator is multiplicative.
* If (m=3b) with (3 ∤ b), keep the (b)-coordinate and lift the (F₃)-coordinate multiplicatively to (0,1,-1 mod 9).
* If (3^a ∥ m) with (a ≥ 2), choose the source element with 3-primary coordinate 3 and all other coordinates zero. Its (a)th power is zero. Every lift has valuation 1 on the 3-primary coordinate, so its (a)th power is nonzero modulo (3^{a+1}). This contradicts preservation of multiplication and zero.

There is never a unital ring section: the characteristic of the target is (3m). If (3 ∤ m) there is a nonunital ring section into the CRT factor, but that is not the 0-and-1-preserving section above. In particular (n=7,s=-1) gives (27→81) in the crossed chart: reduction sees the whole 27-square but no coherent single-panel multiplication copy exists.

## Longer overlaps: a fixed finite test for each itinerary

For a full (not shortcut) legal branch word (w), let (E,O) count even and odd steps. Start (C=0,E=0). An even letter replaces (C) by (C+2^E) and then increments (E); an odd letter replaces it by (3C+2^{E+1}). Then the endpoint chart of either sign has
```
 2^E m_t'=3^O m+D,    D=sC+(t-s)2^E,   
 gcd(m,m_t')=gcd(m,D).
```
Earlier even steps stay in the exponent count when updating (C). If any even step occurs, (D) is odd: the first even step changes an even (C) to odd, and all subsequent updates preserve oddness. Therefore for each fixed such word and endpoint sign the full source quotient can survive at only finitely many starts, namely when (m divides D). The only nonempty legal word with no even step is the single odd step, and its crossed chart is exactly the case (D=0).

More precisely the possible gcds for a fixed legal branch word and signs are **every positive divisor of (|D|)** if (D ≠ 0), and each occurs for infinitely many positive starts. Pack each odd letter with its succeeding even letter, if any; each block then fixes one new parity bit of the shortcut map, and an unpaired terminal odd fixes one last bit. By induction the legal starts form one class modulo (2^{E+δ}), where (δ=1) for an unpaired terminal odd and 0 otherwise: after (e) prior shortcut blocks, changing the start by (2^e) toggles the next parity because the slope numerator is odd. Since (D) is odd and (4n+s) ranges over every residue mod (|D|), CRT combines that class with (4n+s ≡  g mod  |D|) for each (g divides  |D|). This tracks the first skips with real wrapped overlap: on the same chart, (EE,EO,OE) have (|D|=3,7,3), respectively; no (OO) is legal.

## Parallel work in this session

The [crossed quotient and path-survival analysis](https://github.com/eliottcassidy2000/math/blob/665219aac3738d671c15a2aa1cf183f930323b96/research/collatz-two-sided-table-exact-overlap.md) independently gets the whole odd-step source square and distinguishes transient from persistent overlap. The [direct row markers](https://github.com/eliottcassidy2000/math/blob/ed894caa9fd2ec978b5124dffdc9a41b0965a873/research/collatz-two-table-seam-coprime-overlap-and-complementary-lift.md) extract the even and odd Collatz arrows literally from the source square; the [return spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/856e86eb0c6ddfd7bbe3dc5c7eefceb8f86a1377/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md) independently obtains the same-chart hyperbola and arbitrary-word gcd. The extra step here is the coherent section cutoff (9∤m), the explicit carry in the nine panels, and the simultaneous endpoint-sign formula.

## Verification and scope

A separate integer replay checked 8,192 signed one-step edges, 5,112,800 aligned cell reads, 1,247,569 multiplication entries in explicit sections, and both endpoint signs through depth 16 across 6,636 distinct legal words. These checks supplement the formulas, not the proof of their generality.

This extends the [colored signed-table construction](https://github.com/eliottcassidy2000/math/blob/5a93e35de4be867edc9eb3693e5dd9a173c6d1b1/05-knowledge/results/colored_collatz_table_composition_20261203/README.md) from branches on a fixed odd modulus to actual overlaps *between* the edge-sized charts. Adjacent squares can share a divisor staircase, or a whole multiplication quotient across the opposite chart even when no coherent single-panel copy exists. These constructions do not prove descent or decide Collatz.
