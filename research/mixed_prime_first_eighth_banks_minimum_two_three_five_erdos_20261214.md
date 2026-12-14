# Exact first eighth for banks whose three smallest sheets are 2, 3 and 5

Let the four smallest primes in a sheet bank be \(2,3,5,r\), and normalize by the bank's \(H\). The first cost outside \(\tfrac14\mathbb Z\) is
\[
                         r+\frac{77}{8},
\]
with exactly one footprint up to global sign. It is the ordinary equal-signed singleton star \(B+T_2B+T_3B+T_5B+T_rB\) on these four axes, extended by forced binary factors on every other sheet. This is a full-bank result for arbitrary fourth sheet \(r\), not just a family of upper bounds or an unrestricted Erdős #600 result.

The universal [first-eighth theorem](https://github.com/eliottcassidy2000/math/blob/e2311ba52449e155ba2fe134e6579677a4c3be8a/research/mixed_prime_universal_first_eighth_133_over_8_erdos_20261214.md) is the \(r=7\) case and supplies the exact mixed-prefix coordinate and replay. The new step is that the same finite chart controls unboundedly large fourth sheets and all later sheets.

## 1. The largest high sheet leaves only the original three directions

Take \(r\ge11\) and budget \(K=r+77/8<2r\). For a cost outside quarters a block needs at least four high axes: otherwise binary stripping leaves at most three axes and the sum of the sitewise costs is even. In such a block the largest high prime \(R\) is at least \(r\), so \(b\ge2\) is impossible by its \(bR\) slice lower bound.

In the \(b=1\) block, \(K<2R\), and the highest \(R\)-exponent is two. Let the slices be \(F,-F-D,D\). The directional cost is \((\|F\|_1+\|D\|_1)/2^k\) with \(k\) the number of other unstripped axes. Divide the high slice by \(R\): if it had any old high exponent, the old zero-line raw slice bound would make its contribution at least \(2R\). Even a binary amplitude at least two is too expensive, so \(D=RB\) for a binary checkerboard with a fixed orientation. The companion \(F\) has normalized raw cost at most \(K-R\le77/8<r\). Thus none of the old primes at or above \(r\) can be high in \(F\), and they cannot be high in the middle slice either. After stripping there are exactly three other axes, 2, 3, 5. In this chart \(\|F\|_1\le77\).

## 2. All sitewise comparisons shift stably for \(R\ge11\)

For each fixed two-coordinate address of \(F\), any line prefix, including a single entry, has absolute value at most \(\|F\|_1/8\le77/8\). Indeed, split the varying axis into the prefix set and its complement and each of the other two axes into the fixed singleton and its complement. The eight box sums have a common absolute value, using zero sums in every direction. The same bound for a line suffix is immediate as well.

At a site of the binary \(2\times2\times2\) cube in the middle slice, each old-axis cost is a sum of two absolute prefixes, precisely one carrying a term \(+R\) or \(-R\) from the binary cube. All other terms and the perturbation have the above strict smaller bound, so every candidate there is \(R\) plus a fixed expression in \(F\). The \(R\)-direction cost at a middle site is \(R+|F|\) on the same cube. Outside the cube, the binary cube makes no contribution to any relevant prefix. In the first slice all costs are independent of \(R\), and in the high slice all costs on the cube are exactly \(R\). Therefore the total sitewise sum is
\[
                         16R+G(F)
\]
for all \(R\ge11\), with a fixed integer function \(G\). This is a statement about the sitewise maxima, not only about a direction average.

## 3. Reuse one exact chart for the whole infinite family

Run the [standalone scan in the universal theorem](https://github.com/eliottcassidy2000/math/blob/e2311ba52449e155ba2fe134e6579677a4c3be8a/research/mixed_prime_universal_first_eighth_133_over_8_erdos_20261214.md#3-exact-outcome-and-replay) at \(\texttt{scan(11,330)}\): \(330=16\cdot11+154\). This is exactly the list of all signed \(F\) with \(\|F\|_1\le77\) in the three-axis box, with \(D=11B\). It enumerates 484,785 prefix vectors; 2,415 pass the raw cap. Its non-quarter histogram is \(\texttt{\{"330":1\}}\) after fixing the sign of \(D\), and the winner is \(F=-B-T_2B-T_3B-T_5B\). To replay just this claim with the linked scan, evaluate:
~~~js
const z=scan(11,330);
if(z.count!==484785 || z.passed!==2415 ||
   JSON.stringify(z.hist)!=='{"330":1}') throw Error(JSON.stringify(z));
console.log(z.examples);
~~~

Stability therefore gives the first non-quarter cost in any of these largest-sheet charts as \(R+154/16=R+77/8\), with the same sole companion. Since \(R\ge r\), the only chart attaining the proposed bank threshold is \(R=r\). A second block of positive cost would move it above threshold. This concludes the infinite family. The [three-sheet lifting criterion](https://github.com/eliottcassidy2000/math/blob/8d312a0875dd5a42baa57266323eaa5771ddc276/research/mixed_prime_first_quarter_lifting_criterion_20261214.md) uses a similar high-sheet screen; here the new bounded part is the entire **three-dimensional** companion and the four-direction norm is kept site by site.
