# One trit of span replaces the exact endpoint-span audit

In [Lagrange's all-width cap-14 census](./gilbreath-span-collisions-are-unit-endpoint-transfers.md), replace the trusted exact span by **physical span modulo 3**. Keep top parity and the complete adjacent direction log including ties, ordinary gap cap 14, and at most two ordinary gaps above 8. Work on the necessary prime wheel (so in particular actual windows starting above 17). Then:

- Every trusted transcript admits at most two words at all widths, without either endpoint pinned.
- Every colliding pair differs in at least one fresh second-bit cell. Thus one transcript-selected second bit recovers the word whenever anything remains ambiguous.
- At width at least three the second-bit distance is at least three; at width at least four it is at least five. Hence **three** fresh bits correct one lie from width three onward, and **five** correct two from width four onward. The cells can all be selected before reading fresh answers, from the trusted transcript. These are translated cones, not a prime-2 theorem.

## Complete census for the new register

Let u,v be the Lagrange collision pairs of half-gap words and put D_i=(u_i−v_i)/2, an integer by trusted parity. Ordinary span difference is 4ΣD_i, so retain exactly pairs with ΣD_i≡0 mod 3. Under the shared signs, the second-bit discrepancy of the cone comes from iterating adjacent XOR on D mod 2: signed differences of heights agree modulo 2 after dividing the difference by 2. Thus compute Hamming distance without additional real-size data.

```
width             1  2  3  4  5  6  7  8  9 10 11
remaining pairs   1 10 26 24 27 24 13 12  4  6  4
minimum distance  1  2  3  5  7  6 11 14 16 18 20
```
All other widths have zero pairs: the underlying unfiltered collision bank dies at width 16. The 151 pairs have distinct trusted keys when keyed by an entire parity/sign transcript plus this span residue; otherwise two different pairs from the same key would reveal at least three candidates. Exactly 57 pairs have distinct first-positive-hot-depth labels.

## Actual-prime sharpness and why one binary residue is too weak

These starts and half-gap words are from exact consecutive-prime scans; simple trial division across the whole displayed span replays them.

- Width 3, starts 101 and 353, words (1,2,1) and (3,4,3). Same trusted key, distance three, both with no positive hot depth. The three-bit one-lie budget for **word** recovery is sharp.
- Width 4, starts 101 and 9203, words (1,2,1,2) and (3,6,3,6). Same trusted key, distance five, with different first positive hot depth (the latter first goes hot at depth one). The five-bit two-lie budget is sharp even for the **first-hit label**.
- Width 2, starts 41 and 503, words (1,2) and (3,6). Same trusted key and different first-hit labels; distance two, so even the whole fresh cone cannot correct one lie there.
- Starts 197 and 787 give (1,6) and (5,6). The first-hot labels differ, but every second-bit cell agrees and even the ordinary spans agree modulo 8. So replacing the trit by parity of the span-register sum ⌊u_i/2⌋, or by span modulo a divisor of 8, cannot work uniformly.

In a two-word fiber the fault threshold is exactly the usual 2t+e+1 distinct separating cells: using fewer lets an adversary distribute the disagreements between the two candidates after erasing at most e. If the first-hit label agrees on both words, no new read is needed for that label.

## Replay transfer

Use the complete pair enumeration in the linked Lagrange note, **without** imposing the exact-span pin during generation. For its loop over [u,v], retain (u.reduce((s,x,i)=>s+(x-v[i])/2,0)%3===0), set d=u.map((x,i)=>((x-v[i])/2)&1), and sum d across successive rows d=d.slice(1).map((x,i)=>x^d[i]). For the trusted key use Lagrange's key(u) followed by u.reduce((s,x)=>s+x,0)%3 (equivalent to physical span mod 3). Check each retained pair's key occurs once. This reproduces the table and sharp examples using only the published exact finite frontier.

## Archive connections

- [Deep Pascal syndrome](./gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md) separates a dyadic parity image from the actual first-hit claim. Here the adjacent-XOR cone is used only for differences in a trusted sign chamber.
- [Ternary square-sum splice](../05-knowledge/results/ternary_ferrers_square_sum_splice_20261209/README.md) keeps named boundary ports rather than a component count. Here fresh bits are selected inside the one remaining pair's actual difference support.
- [Four-vertex toggle cubes](./tournament-four-class-toggle-cubes-and-hidden-pair-clock_20261215.md) retain a hidden marked pairing despite a coarse classification. Here a single trit collapses all bigger ambiguity fibers to pairs but need not determine their labels.
