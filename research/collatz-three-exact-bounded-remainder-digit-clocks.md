# Three exact digit telescopes for the signed Collatz graph

The [three mantissa clocks](https://github.com/eliottcassidy2000/math/blob/3d87c437c462ce17df541f4332317ef30cd5aded/research/collatz-three-clocks-benford-2-3-6.md) can all be upgraded from Benford frequencies to **specific bounded-discrepancy threshold counts**. Each identity works on a finite marked segment; on a nonperiodic orbit the correction tail tends to zero. These are three views of the same signed product, not independent return probabilities.

For a base B write E_B(x)=floor(log_B x), f_B(x) its fractional part, and let P be the actual magnitude divided by the bare multiplier on the segment. The normalized log gain along a segment is the sum of log_B(1+s/(3x)) at its odd inputs. On either signed nonperiodic orbit this converges absolutely by the [reciprocal height budget](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md). Thus changes in log_B P over sufficiently late blocks are uniformly small even if the blocks are long.

## Base 3 on the shortcut clock

The [exact ternary trit identity](https://github.com/eliottcassidy2000/math/blob/83a72805196d7d56b448e9014d04270c1a5ed882/research/collatz-leading-ternary-trit-exact-balanced-count.md) gives
```
count(leading digit 1) − N log_3 2
 = f_3(end)−f_3(start)−log_3(P_end/P_start).
```
The marked threshold is 2·3^p, even, so the two odd source neighbors cannot be moved across it by the signed unit.

## Base 6 on the full, unhalved table clock

Use x→3x+s at odd sources and x→x/2 at even sources. Define b(x)=1 if the leading base-six digit is 1, equivalently 6^p<=x<2·6^p for p=E_6(x). Then
```
E_6(next)−E_6(x) = 1_(x odd) − b(x).
```
Halving either drops a scale or stays, according as x<2·6^p or not. The odd update crosses 6^(p+1) at the same even source threshold 2·6^p, and the nearest odd source neighbors (2·6^p±1) land strictly on the corresponding sides for either sign. Other scale boundaries are out of reach. For the full clock the exact real log evolution is log_6(x)=odd_count−time·log_6 2+log_6 P, because log_6 3+log_6 2=1. Consequently the same formula as above holds with B=6 and N counted in full elementary steps. This is an exact first-digit law in the **literal** table graph, not only in the shortcut graph.

## Base 2 on odd sources

Use x→(3x+s)/2^a with a=v₂(3x+s) between consecutive odd states. Define c(x)=1 when the binary mantissa x/2^E₂(x) is at least 4/3, and 0 otherwise. Then
```
E_2(next)−E_2(x) = 1+c(x)−a.
```
The only exception is a plus step with 3x+1 a power of two: then the actual exponent is one larger. It jumps to odd state 1, so no nonperiodic plus orbit has such a step. A minus step cannot change the floor exponent of 3x: a downward subtraction of one could cross only if 3x were itself a power of two, impossible. The uncorrected exponent difference for multiplying by 3 is 1+c(x) by the definition of 4/3. Telescoping along N odd-to-odd steps gives
```
count(c=1) − N (log_2 3−1)
 = log_2(P_end/P_start) − [f_2(end)−f_2(start)].
```
With a plus power-of-two exception, subtract its count on the right. This threshold is not an ordinary first binary digit, which is always 1; it is a named mantissa cut.

In every nonperiodic case the discrepancy of these counts on a late block is at most one plus the remaining normalized log correction. The different clocks are synchronized by the same actual register; no independence of their threshold counts is implied.

Archive ingredients: [exact signed diagonal thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md), [ordered boundary terms](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md), and [the distinction between symbolic and physical clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fifteen-rule90-physical-versus-scalar.md).
