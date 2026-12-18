# Swap-cube minima with a prescribed number of lower ancestors

Combine [Poincaré’s independent adjacent-swap cubes](https://github.com/eliottcassidy2000/math/blob/c7b590f155d03b51bb3c91250d7a6e3e3a3738bd/research/collatz-independent-swap-join-cubes-primitive-ternary-budget.md) and [Hardy’s lower-ancestor collar](https://github.com/eliottcassidy2000/math/blob/b157864ddaa1fb300a4b3277d2c0eeddbfe4d91d/research/hardy-collatz-many-parent-collar-with-certified-lower-ancestors.md). Work on either signed rail T_e(x)=(3x+e)/2^v2(3x+e), e=±1. A cube uses r≥1 independently swappable adjacent unequal pairs, in a common positive-exponent word. In addition to one shared terminal odd integer, demand d successive strictly smaller positive odd ancestors from **each** start. The ancestor halving steps are not included in the forward halving budget H.

**Exact minima over this class:**
```
d smaller ancestors:         H = 2r + 3^d · 3(9^r−1)/4
also a live last ancestor:   H = 2r + 3^d · (33·9^(r−1)−9)/4.
```
The second request means the last smaller ancestor must itself have an odd predecessor, not that a (d+1)st smaller ancestor is required. The formulas include d=0 and recover the earlier cube budgets. For r=2,d=1 the minima are **184** and **220**, not the d=0 costs 64 and 76.

## Proof retaining the named starting lane

Let k be the common length and let C be the unsigned affine constant for each word. For a common odd terminal y each start is x=(2^H y−eC)/3^k. An adjacent swap at position j (j earlier odd steps costing U halvings) changes C by ±3^(k−j−2)2^U(2^b−2^a), independently of the other swaps. For large y the path is positive whenever its integer inverse congruence holds. The only strictly smaller odd inverse step is w=(2x−e)/3. After d such steps, w_d+e=(2/3)^d(x+e), so d smaller ancestors are possible precisely when x≡−e mod 3^d once the starts are sufficiently large. This reserves the single terminal residue
```
2^H y ≡ eC − e·3^k (mod 3^(k+d)).
```
All 2^r paths meet the same reservation iff each swap's constant difference is divisible by 3^(k+d). For unequal positive a,b, this requires b−a=±2D with 3^(j+d+1)|D, by v3(4^D−1)=1+v3(D). Position the r disjoint pairs as early as possible j=0,2,…,2r−2, take each smaller exponent 1 and the least allowed D. Any shift later or filler increases the minimum. The resulting geometric sum is the first formula.

For a live last ancestor, let y vary through its joint progression of odd terminals. Its next ternary digit translates all last-ancestor residues modulo 3 by the same arbitrary amount. A switch is active at that digit iff v3(D)=j+d+1; its increment in the last ancestor's residue is then nonzero. Two or more independent active switches hit all three residues by subset addition, so at least one ancestor is divisible by 3 under every translation. At most one active switch lets a common translation avoid zero. Make every earlier switch pay for the additional digit; the most expensive ordinary switch is the last, so leaving it active saves the most. This gives the second formula. For all positions, sum the higher prices except the largest, then add its ordinary price; that expression is coordinatewise increasing in the sorted positions, so adding gaps or later positions cannot improve the bound.

All constructions give true distinct starts because different words with fixed k,H have different C by the binary read. For a sufficiently large terminal the old merge-tree argument also excludes accidental earlier meetings between different suffixes; adding the d common inverse steps preserves distinctness because each is affine injective.

## Concrete four-start checks, plus rail

For 184 use pairs (1,19),(1,163) and terminal 485. All four starts have a smaller odd parent; in the word order low/low, high/low, low/high, high/high, those parents are congruent to (2,1,1,0) mod 3. For 220 use pairs (1,55),(1,163) and terminal 971. There the parents are (2,2,1,1) mod 3, so all four are live. The starts can be reconstructed exactly from x=(2^H y−C)/81, avoiding large decimal transcription. Direct odd-map iteration verifies the designated valuations and shared terminal.

## Archive transfers

- [September signed multiplicand sources and arcs](https://github.com/eliottcassidy2000/math/commit/468ef9c98455c77ae86b96db3a3fee36d107cffa) asks to keep the origin of the affine shift. Here the lower inverse is linear only in x+e.
- [November transported ternary offsets](https://github.com/eliottcassidy2000/math/commit/f6d5304849e50b29df6e368239e92fffa92e57e3) points to transporting a residue through a named inverse depth instead of charging all depths with one digit.
- [November complete ready inverse](https://github.com/eliottcassidy2000/math/commit/09f359d9512d015d858ca97b9cd7633d8ae30a24) separates a known inverse itinerary from its surviving residue class. Here the extra ternary digit is a universal readiness check across the whole cube.

This measures the price of adding marked lower ancestors within the adjacent-swap architecture, not a bound on arbitrary Collatz forks or a descent certificate for every seed.
