# Ten is the exact first two-step separation for the seven wrapper

Let W(B) replace marked vertex 9 of the ten-site seven founder with a nonempty tournament B, maintaining its unique exterior exit to vertex 1. Founder masks are [678,160,1018,1011,995,960,899,768,515,2], with labels 0 to 9. Let I_B(x) count all disjoint directed odd-cycle packs, and Q_B(x) count those covering all vertices. Put n=|B|.

The peer supplied ten-site witnesses with equal (all F_q, I(−2), Q(−4)) but distinct negative-cycle evaluations after two wrappers. **Ten is minimal.** The mechanism is a closed evaluation, not a search through eight- or nine-site tournaments:
```text
I_W(−2) = 44·2^n −55 I_B(−2) −20 Q_B(−4),
Q_W(−4) = 8 Q_B(−4) +20 I_B(−2) −44(−1)^n I_B(6).
```
Thus for a matched input register the second-wrapper difference is exactly 880(−1)^n ΔI_B(6).

## Complement-parity identity

For fixed x set P_odd and P_even to be the sums of H(B[U])Q_(B−U)(x) over nonempty U of odd and even size. Apply the [Rédei–Berge packing formula](https://arxiv.org/abs/2307.05569) inside U. For a total packing of c cycles and w uncovered sites, every uncovered site must lie in U because its complement is completely covered. Each cycle may be in U with weight 2, or outside with weight x. With a sign for |U|, the uncovered sites contribute (−1)^w, and each selected cycle changes sign because it is odd. Since w≡n−c mod 2, the two binomial sums give
```text
P_odd  = [I_B(x+2) − (−1)^n I_B(2−x)]/2,
P_even = [I_B(x+2) + (−1)^n I_B(2−x)]/2 − Q_B(x).
```
The subtraction removes U empty. The exterior contributions have Q_ext(−4)=−16. For a crossing cycle, count paths from exit 1 to any return vertex, weighting by Q(−4) of the unused exterior: even path size gives −16 and odd size gives 6. Thus Q_W(−4)=−16 Q_B(−4)+64 P_odd−24 P_even, yielding the second row.

For the first row replace complete-cover weights by I(−2); the three exterior numbers become −31,−32,−12. In the unsigned sum the two pack weights cancel (2−2), so only the empty packing survives, leaving 2^n free choices. In the signed sum uncovered sites cancel, leaving Q_B(−4). Subtract the empty U term I_B(−2) in the even part. Multiplying crossing counts by −2 yields the first row. The exterior constants are directly replayable on the nine retained sites: enumerate directed odd cycles of each support, use the least-site recursion for Q and sum over supports to obtain I; enumerate every actual path starting at 1 with a distinct last vertex and look up the corresponding unused support. No larger wrapped board is needed for the evaluations.

## Sharpness

Below nine sites F_1=I(2) and I(−2), together with I(0)=1, determine I by interpolation in degree at most two. At nine any remaining difference is a multiple of x(x²−4). Its degree-three coefficient is the difference in complete triple-triangle covers. The only complete covers at nine are single 9-cycles and three triangles. The q coefficient of F_q is twice the 9-cycle count, so equality of F and Q(−4) forces equality of triple-triangle covers as well. Consequently I(6) agrees through order nine and two wrappers cannot separate.

The ten-site peer witnesses, independently checked by subset convolution and least-site cycle recursion, are:
| Masks | I(−2) | Q(−4) | I(6) | Q_W(−4) |
|---|---:|---:|---:|---:|
| [668,893,456,896,108,461,521,82,209,436] | −287 | 4160 | 52465 | −2280920 |
| [10,236,169,400,519,985,157,529,215,335] | −287 | 4160 | 53041 | −2306264 |

Both are strong, and their common color polynomial is q^10+60q^8+914q^6+3730q^4+2712q². Their second-wrapper negative evaluation differs by −506880, first minus second. The color profiles remain equal under each uniform substitution. The minimality concerns this exact two-wrapper observer, not arbitrary host constructions.

Archive parallels: [guarded-root matching](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/chanpak_construction_survey_20261130/FIBER.md), [the first signed joint collision](https://github.com/eliottcassidy2000/math/blob/98d625495957e23a58e92092b01b6a403e39aa14/research/first-color-and-negative-cycle-joint-collision.md), and [the cyclic-envelope complete-cover correction](https://github.com/eliottcassidy2000/math/blob/6d18e0024722d5cd72652b1600cdf0a30a4aaffc/research/cyclic-envelope-joint-odd-cycle-transform.md).
