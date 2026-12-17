# Every positive delay is possible after a single residue-preserving gap shock

The finite [cutoff-free prime-prefix census](https://github.com/eliottcassidy2000/math/blob/427f32e3b36f5558800c1b508a826d899a39ae96/research/gilbreath-leading-wall-all-positive-mod4-single-gap-shocks-through-997.md) initially saw powers of two, and [the longer census](https://github.com/eliottcassidy2000/math/blob/7bb1fd033fc720977a85088c5ea79eab78a2d594/research/gilbreath-leading-wall-all-positive-mod4-single-gap-shocks-through-997.md#extension-through-the-last-prime-below-3000) found a delay of ten. Synthetic tapes admit an exact infinite construction: the same edit of size four at the same early gap can wait an arbitrary prescribed number of appends. For arbitrarily large odd delays the construction can even preserve the complete unordered gap histogram and both endpoints. These are increasing odd tapes after the initial 2, not consecutive prime counterexamples.

## Construction and all-size proof

Take the prefix (2,3,5,9,11). Append n≥2 labels 13,15,…,11+2n, then append a gap 6 and a final gap g, where
```
 g = 4n+10 if n is even,   4n+12 if n is odd.
```
Compare the original tape with the one obtained by increasing the gap 11→13 by 4 (translating the tail by 4). Delay means the number of successful affected appends before the first failure.

Write the right-edge state as the newest label followed by the fold entries. Appending a gap d starts with d and then repeatedly takes absolute differences against the previous edge after its newest label. The prefix through 11 has wall 1 at every positive depth. The first two affected appends have original post-label states (2,0,2,2,1) and (2,0,0,2,0,1), versus (6,4,2,2,1) and (2,4,0,2,0,1) after the edit.

Write 0^a and 4^a for consecutive copies. For n≥2 the tail after the newest label at the end of the gap-2 run is as follows:
```
 parity     original                         edited
 even       (2,0^n,2,0,1)                    (2,0^(n−2),4,0,2,0,1)
 odd        (2,0^n,2,2,1)                    (2,0^(n−3),4,4,2,2,1)
```
Start at n=2. Appending a 2 turns the initial 2 into 0; crossing the indicated zeros does nothing, then folding through the fixed tail gives the other displayed state. This proves the table by induction, including n=3. In particular both walls remain 1 for the entire run.

After the gap 6, one direct fold gives:
```
 parity     original                         edited
 even       (6,4^(n+1),2,2,1)                (6,4^(n−1),0,0,2,2,1)
 odd        (6,4^(n+1),2,0,1)                (6,4^(n−1),0,4,2,0,1)
```
Both still end at 1. On the final append subtract 6 and then traverse the repeated 4 entries. In the even case the original reaches 0 and the edited reaches 8 before their fixed tails. In the odd case the corresponding values are 2 and 10. Folding through the shown tails gives **1 and 3** in both cases. Hence the delay is exactly n+1. For delays 1 and 2 one can use respectively (2,3,5,9,15,19,21) with +4 on 15→19 and (2,3,5,9,11,17,31) with +4 on 9→11. The shortest delay-three witness is (2,3,5,9,11,13,19,35) with +4 on 11→13.

## Restore the endpoints and all gap multiplicities for unbounded odd delays

For even n, extend the baseline by one more gap 6. Swap that terminal 6 with the first 2 after label 11. Until the final originally prescribed label the altered tape is exactly the one already proved to fail. The terminal swap restores the endpoint and preserves every residue mod 4 and the complete gap histogram. We only need to check that the **baseline** still holds at the appended donor gap.

Its prior edge, after the newest label, is (g,4n+4,4n,4n−4,…,0,2,0,1). Start with the donor gap 6; the first two folds leave 0. The next folds act by four times the descending list n,n−1,…,0. In units of four any initial block (m,m−1,m−2,m−3) leaves 0 when entered at 0, so the remaining even length reduces to the cases m=0 or 2, leaving 0 or 1 in these units. The tail (2,0,1) sends either 0 or 4 to wall 1. Therefore the longer baseline has wall 1 too. This gives delays 3,5,7,… even when comparison tapes have the same endpoint, residues, and full gap histogram, strengthening the [finite prime-based swap witness](https://github.com/eliottcassidy2000/abstract-structures/blob/efc149e204bfc7498308821db00e50d272a909b2/concepts/exact-vs-noisy-traces/gilbreath-leading-wall-gap-swap-histogram-obstruction.md).

## Finite checks and limits

To verify the shortest delay-three claim without bounding the gaps, start at right edge (3,1). Invert every right-edge fold from {1}, using branches c±x where nonnegative, and keep only odd new labels exceeding the latest label. This generates exactly all eligible baseline continuations. Whenever two valid labels differ by a positive multiple of four, start an edited edge with the larger. For later baseline labels add the fixed shift on that branch; discard after its first failure, or when its edge excluding the newest label agrees with the baseline (then every later difference agrees). Counts at lengths 2 through 8 of baseline tapes are 1,1,2,6,27,180,1786. The first delay-three failures appear at length eight, with 17 such tape/edit pairs ending there. In this count an edit may be at any gap after 3. No arithmetic property besides monotone odd labels and the two wall tests enters the enumeration.

As in [Odlyzko, §2](https://paperzz.com/doc/9341473/consecutive-primes---american-mathematical-society), the mod-4 evolution is an exact binary Pascal shadow. In the present construction the two residue tapes agree throughout, yet a fixed integer difference is carried for as many steps as desired. The [archived boundary/carry comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) isolates the missing integer carry; the infinite example shows one cannot replace it by a universal finite waiting rule based only on the shock size, even with one gap shift. The terminal gap grows with the delay, and the padding uses repeated gaps of 2, so the construction does not transfer to genuine prime sequences or prove a lower bound for their delays.
