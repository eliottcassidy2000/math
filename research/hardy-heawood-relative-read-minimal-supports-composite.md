# Relative Heawood read values over every composite precision

Combine [the absolute all-modulus support audit](https://github.com/eliottcassidy2000/math/blob/4e1c66b3eaf58cb7ef77af063b04eda4ec499904/research/heawood-hexagon-reading-minimal-supports-all-moduli.md) with [the relative finite-field audit](https://github.com/eliottcassidy2000/math/blob/162a4e4cea71414a4b0e2d192ad172a55ec42ba5/research/heawood-relative-hexagon-readings-restore-ternary-erasure-patterns.md). We price erasures of original reports, not supplemental flag calibration.

Let L be the integer image in Z^28 and S its saturation. The augmented image L^+=L+Z*1 is the integer lattice whose reductions represent relative words before dividing by constants. The all-one report is in S, and its order in S/L is exactly six: the unique rational flag vector giving constant-one reports is the uniform sixth. Since S/L=(Z/2)^13 plus Z/3, we get S/L^+=(Z/2)^12. In particular there is no residual ternary condition at *any* precision.

The exact relative result over Z/m is:
 
| m | Distance | Minimum support sets | Minimum relative words |
|---|---:|---:|---:|
| 2 | 8 | 21 | 21 |
| greater than 2 | 4 | 315 | 315*(m/gcd(2,m)-1) |

Indeed L^+ still satisfies both K8 checks: all vertex totals equal t, and sum of edge reports equals 4t. The latter must be imposed before reducing and eliminates the three-edge triangle ghost at even precision. Thus each word of weight four is a four-cycle with alternating scalar or a perfect matching with constant scalar. For each primitive pattern w, the scalar c is unrestricted if m is odd, and must be even if m is even. The reason is that S/L^+ is elementary binary, and no weight-four primitive pattern is in the augmented binary code (its new coset has minimum weight ten). The same saturated-lattice argument as for L works for all prime powers: if an integral c*w differs from an actual augmented read by a multiple of p^a, the difference lies in p^a*S, which is already in L^+ locally. This leaves only the parity obstruction. Distinct minimum representatives cannot differ by a nonzero constant (their supports together use at most eight coordinates, or at most sixteen in the binary case). This proves the word count, not just the support count.

So the absolute exceptions 3 and 6 both disappear. At precision 3 there are 630 minimum relative words; at precision 6 there are also 630, but every minimal representative uses only even residues. The equality of those counts conceals the difference in the actual coefficient register. None of these read-code statements bounds the Hardy–Littlewood triangle deficit.
