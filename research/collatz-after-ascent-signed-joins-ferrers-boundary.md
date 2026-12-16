# Two signed table joins after an arbitrarily long initial odd run

Use the shortcut T_s(x)=x/2 on even x and (3x+s)/2 on odd x, s=±1; words are chronological, 1=odd and 0=even. In shifted coordinates Z=x+s the numerator updates are 1: Z↦3Z/2, 0: Z↦(Z+s)/2. These are computations on named integers, not inferred from a cycle drawing.

## What the early boundary really says

On the plus rail, for odd n>1, descent before **processing the third odd input** occurs exactly for n=1 mod 4 or n=3 mod 16. The first class crosses on 10, the second on 1100. To see necessity, if the first two shortcuts are odd, their landing is (9n+5)/4; one following even step still gives (9n+5)/8>n. A second following even step is possible precisely at 3 mod 16 and gives (9n+5)/16<n. This is a local early budget, not a description of every word before the first occurrence of substring 111 farther down the orbit. There is no forced early crossing on a prefix 111; n=2^k u−1 (u odd) has exactly k initial odds, with k unbounded.

## First pocket: a join through the second halving

Let n=2^k u−s, u odd positive and k≥3. Write Z for the shifted coordinate after the first k−2 odd steps of n. Then Z=4·3^(k−2)u. If 3^k u≡s mod 4, use the smaller seed m=3·2^(k−2)u−s, which has the same first k−2 odd steps, arriving at shifted coordinate 3Z/4. From there:
```
n-side 1100:   shifted landing (9Z+12s)/16
m-side 01:     shifted landing (3(3Z/4)+3s)/4
```
The congruence makes both words legal and these expressions equal. Thus the paths meet after k+2 versus k shortcuts. For plus and k≥4, the n-path has not yet fallen below n, even at the join, because its final slope 3^k/2^(k+2) exceeds 1 and the bias in shifted coordinates is positive. The branch certifies n by strong induction on the smaller m; it is not a claimed forward fall. This pocket is exactly half the odd u for each k. A still-above-seed example is 79 and 59: their common landing is 101.

## Second pocket: a one-halving exit still has a later join

Take 3^(k−2)u≡147s mod 256. This forces the ascent's first even landing to have valuation **one**, so the first pocket does not apply. Keep n as above but now m=2^(k−2)u−s. The common initial k−2 odd steps reach shifted values Z=4·3^(k−2)u and Z/4. The local chronological splice is
```
n-side 1101000001:   (81Z+1524s)/1024
m-side 01011100:     (81(Z/4)+381s)/256.
```
They are equal as exact affine maps on their guarded domains. For s=+1 the local unshifted seeds are 587 mod 1024 and 146 mod 256; for s=−1 these residues are negated by T_−(−x)=−T_+(x) on signed integers. The word and legality follow from the single residue read on either rail. This selects one of 64 odd-address classes inside the valuation-one exit for each k. For plus and k≥10 the original seed remains below every positive-time vertex through the meeting: among local prefixes the smallest slope is 27/512, attained just before the last shortcut; (3/2)^(k−2)·27/512>1, and all shifted offsets are nonnegative. Example: 183295 and 45823 meet at 371594, after 18 and 16 shortcuts. The shorter seed goes much higher than itself too, so neither a low terminal height nor an equal-time join is necessary. Big-integer-free exact replay over tested k≤14 and odd u<512 checked 3,376 signed instances across both pockets.

## Table graph and first-hit board

Use the full map C_s (odd step 3x+s, even step x/2) to draw the table graph, expanding each shortcut 1 into an odd and then an even edge. Put the arc out of x on the square modulo M=4x+s, and let the M=1 zero square be a separate fixed vertex. Targets in table coordinates are 3M+2s and (M+s)/2. The 3x−1 sheet starts with modulus arrows 3→7, 7→3, 11→31, 15→7. On the plus sheet the known cycle reads 5→17→9→5; 3,15,7 are the companion table sizes at those three sites, not the actual plus arc labels. No uniqueness assertion is needed. Preserve the existing [CRT same-product seam](collatz-signed-modular-table-wedge-carry-law.md): adjacent modulus sizes are coprime, and the two marked residues of xy determine xy on the smaller shared square. This includes the centered triangular wedge but neither requires a tournament nor equates terminals merely because a cell color agrees.

For a fixed seed n, plot forward time i against the reverse budget j. A box passes if some endpoint at time ≤i has a smaller named positive predecessor within ≤j edges. Failing boxes form a Young down-set. Store its first-hit frontier and the actual pair of words at a passing corner; a test only at time i is not this monotone board. Reverse arrows on shifted coordinates are Z↦2Z−s and, when legal, Z↦2Z/3; choosing a ternary-divisibility branch is not a proof of a height inequality. The [deep Berggren collar](berggren-ternary-collar-sharp-raw-height-wall.md) similarly keeps a height constraint separate from an address constraint. The [Zeckendorf pairing archive](../07-reflections/zeckendorf-non-consecutivity-pairing.md) suggests retaining a skipped move as part of the address; here the actual two words, not a Fibonacci identification, authenticate that move. The [Gilbreath boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/folded-boundary-read-versus-contiguous-budget.md) motivates keeping the interior holes and first-hit record, rather than a final threshold only. <https://eliott-cassidy.slack.com/archives/C0CR5PHT4LR/p1797429560352759> uses a one-shortcut smaller-source receipt near the logarithmic crossing; the two signed splices here use different numbers of shortcuts and apply after arbitrarily long ascents without proximity to that crossing.

The other valuation-one addresses remain outside this splice menu. This is not a proof of Collatz.
