# Complete span spectra for prescribed endpoint folds

Let t nonnegative-driver folds F_c(x)=|x−c| act on [a,a+L], a≥0. Prescribe endpoint outputs A,B and output cap H≥max(A,B). The earlier [endpoint maximum and rigidity](https://github.com/eliottcassidy2000/math/commit/f45ad0518b1d40edd9b913946f5d0b7e4a53f011) leaves open holes at shorter spans. For three or more folds there are **no holes** beyond the endpoint variation lower bound. Moreover the sharp feasible interval depends on whether H is merely a cap, has to be attained, or is the top of a required full output range.

## Three spectra, t≥3

Write U=(2^t−2)H+A+B. The real feasible spaces are:
| output requirement | exact admissible input lengths |
|---|---|
| contained in [0,H] | [|A−B|, U] |
| contained in [0,H] and hits H | [2H−A−B, U] |
| equals [0,H] | [2H−|A−B|, U] |

Necessity: the total variation of the fold word equals L (unit-slope pieces), and each output requirement imposes the displayed minimum travel from A to B. The upper bound U is the [endpoint span bound](https://github.com/eliottcassidy2000/math/commit/f45ad0518b1d40edd9b913946f5d0b7e4a53f011) (can also sum lengths of the pre-last monotone segments in its containing interval).

We construct on an input starting at zero. An arbitrary a translates the first marked fold center by a, which leaves every subsequent output unchanged. A useful two-fold producer for later use is: to obtain endpoints u,v under cap C for any \(u+v≤L≤2C+u+v\), put d=(L−u−v)/2 and use (d+u,d). The intermediate endpoints are d+u,d+v and its range includes [0,d], so the output hits zero. Its cap is max(d,u,v)≤C.

**Merely bounded.** At t=3 split the target range at A+B and 2H+A+B. In the low range write z=(A+B−L)/2 and F_(A−z) gives endpoints A−z,B−z with range [0,C], C=max(A−z,B−z). Then (C,C+z) translates it by z. In the middle range use the two-fold producer at cap H with (u,v)=(A,B), pad by F₀. In the upper range take the producer at cap 2H with endpoints H+A,H+B and append F_H. For t≥4, the t−1 bounded theorem with these raised marks under cap 2H admits the whole desired interval; the final F_H gives A,B under H.

**Hits H.** At t=3 take the producer under cap 2H, then append F_H. Using (u,v)=(H−A,H−B) covers [2H−A−B,6H−A−B]. Using (H+A,H+B) covers [2H+A+B,6H+A+B]. They overlap, and both pre-last outputs hit 0, which is sent to H. For t≥4 use a pre-last word that hits 2H, with marks H+A,H+B. This gives the exact lower threshold 4H−(H+A)−(H+B)=2H−A−B and continues to U; the final fold sends 2H to H.

**Hits both 0 and H.** At t=3 use the producer under 2H with one plus and one minus sign in (H±A,H±B), chosen so the endpoint sum is 2H−|A−B|. For the upper range use both plus signs; the intervals overlap. The pre-last range includes 0 and at least H, hence applying F_H hits both ends. For t≥4 keep the t=3 lower range by padding. Use the t−1 full-range theorem under cap 2H with raised endpoints H+A,H+B for the remaining lengths: it starts at 4H−|A−B|, overlapping the t=3 range, and reaches U.

For integer data the three spectra are restricted only by L≡A+B mod 2. This parity is necessary since every fold preserves parity of differences, and the displayed construction uses no half-integral driver when the parity law holds. Integer breakpoints and slopes ±1 also mean that the attained extrema are witnessed at integer inputs. For just a single parity shelf with a cap (without requiring exact extrema), replace H by H_p+1, where H_p is the largest allowed output of the marked parity. The 1-Lipschitz interpolation gives necessity, and integer folds round the effective real cap back down to H_p on that shelf. This extends the [single-rail cooling clock](https://github.com/eliottcassidy2000/math/commit/569fbccf2853e5676dbb147d1c212d3da5b9e3e8) from a maximal bound to every admissible shorter length.

## Exact output band [K,H] with a positive floor, t≥4

Suppose K>0, A,B∈[K,H], and put W=H−K. Now the feasible lengths are exactly
\[
 [\,2W-|A-B|,\ (2^{t-1}-2)W+2H-A-B\,].
\]
For sufficiency, use the t−1 full-range theorem for [0,W] with endpoint values H−A,H−B. One final F_H reflects that range onto [K,H], with the prescribed marks. Necessity at the lower end is again the minimum total travel. For the upper end, consider the last fold at which a height zero was attained (if there is none, all folds are isometries and L=W). Its range is [0,W], since the suffix is all isometries. If exactly one fold follows, that fold has to reflect, and the endpoint span bound gives the stated U′. If two or more folds follow, either endpoint orientation is possible, but the last zero-tick has depth at most t−2. Even the larger of the two bounds at that depth is no bigger than U′: for marks A−K,B−K instead of H−A,H−B the comparison is
\[
 U' - [(2^{t-2}-2)W+A+B-2K]
 =2^{t-2}W+2(H+K)-2(A+B)\ge0.
\]
The integral rule is again precisely L≡A+B mod 2. A positive floor has therefore removed an entire creasing fold from the sharp span, not just reduced its amplitude. Example: at t=4, marks A=B=5, an exact output [2,5] has input spans 6 through 18, while exact [0,5] permits 10 through 80.

**Replay.** Constructed and checked 78,316 bounded integer configurations (17,479,588 integer heights, H≤6, t=3,…,7) and 54,816 exact-max or full-range configurations (H≤7, t=3,…,5). The arguments are formal for each whole real interval, not extrapolations from the tests. This is a synthetic endpoint placement result, not a theorem that the required words occur on prime diagonals.
