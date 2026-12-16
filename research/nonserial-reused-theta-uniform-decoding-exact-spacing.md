# Uniform repeated-length decoding and its exact count spacing

[Euler's repeated-length source theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a71b2dd9ed706985bd406f7279ff195b3c78e00e/sources/nonserial-two-level-repeated-theta-lengths.md) saves mk edges by using lengths 2 through m+1 for m unit-amplitude sectors and lengths 2 through k+1 for k shortcut sectors. Its Laurent argument proves decoding for sufficiently large primes. In fact the sharp address-alphabet threshold p≥2(m+k)+1 is sufficient, without any exceptional primes. The read also has an exact minimum spacing.

## A finite tail bound, not an asymptotic expansion

Use the [shortcut carriers](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cd47bfe020b345af91c0bd22e8270c99b1652bb4/sources/nonserial-terminal-connector-sharp-decoding.md), with initial bundle sizes a,b in {(2,2),(3,2),(3,3)} and j appended triple bundles, so m=ab·3^j, k=3^j. Put B=p−1, s=a+b−1≥3, C=B−s=p−a−b, and define
$$
A_l=(B^l-(-1)^l)/p,\quad U_l=1/A_l,\quad V_l=C/A_l .
$$
After absorbing signs, the possible difference of two reads divided by the common product P of all moving path factors is a signed sum of the U_l and V_l, with each coefficient in {−1,0,1}. Group by putting U_l together with V_(l+1) when present. The first group l=1 has only V_2. The identity A_(l+1)=BA_l+(-1)^l gives A_(l+1)≥(B−1)A_l. The entire later-group absolute contribution after group l (even allowing both members at every future index) is at most
$$
T_l \le \sum_{i\ge l+1}(U_i+C\,U_{i+1})
   \le \frac{2B-s-1}{B-2}U_{l+1}\le 2U_{l+1}.
$$

For the first nonzero group, an unmatched term or same-sign pair contributes at least C U_(l+1): indeed U_l=(B+(-1)^l/A_l)U_(l+1)≥(B−1)U_(l+1). Our prime range gives C≥5. An opposing pair has exact residual magnitude
$$
U_l-V_{l+1}=\left(s+\frac{(-1)^l}{A_l}\right)U_{l+1}
          \ge (s-1/A_l)U_{l+1}>2U_{l+1},
$$
since a pair requires l≥2 and A_l>1. In both cases the first nonzero group wins against *every* possible later choice. This is uniform in the number of stages and applies at the minimum allowed alphabet size whenever it is prime.

## Exact minimum spacing, and an actual decoder

Let M=m+1 be the largest unit length. The minimum difference of distinct normalized reads is exactly U_M. For first difference l≤M−2, the preceding margin is at least (1−1/A_l)U_(l+1) for a paired group and at least (C−2)U_(l+1) otherwise. These exceed U_M because the next adjacent ratio is at least B−1≥9 and paired groups have A_l≥A_2≥9. For l=M−1 the group has only U_(M−1), since k<m and no shortcut factor has length M; the entire remaining tail is only U_M. For l=M the difference is exactly U_M. Flipping just the longest unit path attains that value.

Thus the physical integer reads have exact minimum spacing P/A_M, including multiplicities in P where a length is reused. An additive error strictly below half that spacing permits unique reconstruction; the threshold is sharp for arbitrary real error by the midpoint of a closest pair. This is a statement about arithmetic reading precision, not prime height. To decode without enumerating the 2^(m+k) readings, subtract the known baseline and process groups in order. At each group test its at most four possible contributions and the interval from the minimum to the maximum possible remaining signed tail. Its width is the sum of the later absolute weights, at most T_l. The inequalities above make these intervals disjoint; even enlarged by a noise radius strictly below U_M/2 they are disjoint, since the same first-difference estimate gives separation at least U_M between the intervals. Choose the unique interval containing the read, subtract its group contribution, and proceed.

## Exact stock thresholds for the specified construction

With minimum theta lengths from Euler, the combined edge count is
$$
Q=E+1+\frac{m(m+3)}2+\frac{k(k+3)}2 .
$$
The proof works for every prime p≥2(m+k)+1. Thus under edge-private literal realization the first precision-two prime is exactly the first prime satisfying both p≥2(m+k)+1 and p≥Q+2. At any sufficient alphabet prime, higher digit depth only needs the stock condition (p−2)p^(n−2)≥Q. For E=5,6,7,8,9,10 the edge counts are respectively 22,36,64,108,208,425, giving first private-stock primes 29,41,67,113,211,431. These are thresholds for this optimal repeated-length theta construction, not for arbitrary reuse of collision slots or a general characterization of arithmetic models.

## Archive transfers

* The [mixed-radix root-phase atlas](https://github.com/eliottcassidy2000/math/commit/16caced745c530abbe8e0c72a7cc76615c4e1f61) places exact disjoint guard intervals before going to finer stages. Here a group choice has a whole interval of possible completions, and separating these intervals gives a decoder.
* The [tight Fermat trace lattice](https://github.com/eliottcassidy2000/math/commit/3eb17da4f5042afecbb9ed4939aad37fde8f4d51) separates exact integer constraints from the additional question of actual realization. Here the normalized minimum gap is converted to the integer P/A_M, while legal chart stock remains a separate condition.
* The [Catalan deletion loss certificate](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff) forces absence of repeated subset sums by minimal support. Here explicit first-difference dominance supplies that absence, and also computes its robustness margin.
