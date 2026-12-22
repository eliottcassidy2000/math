# The sharp critical carry lower bound loses only O(r²)

The [quantitative lower note](https://github.com/eliottcassidy2000/math/blob/0aa08e04bd2578861ab7dfefe1e6636229e11b81/research/principia-critical-carry-quantitative-lower-error.md) gets the sharp leading coefficient with an O(r² log r) error by taking a prefix whose digits are uniformly close to the cap. A weighted total deficit removes that logarithm:
```
L_min(r) ≥ (4 log(17)/(π² log(81/64))) r³ − O(r²).
```
As before this is the unrestricted signed model.

Use the reverse carries e_j=81y_j−64y_(j+1), y_0=b=17^r, y_L=0, and |e_j|≤D=17b+65. Set q=81/64, τ=ln(17)/ln(q), and z_j=D/17−y_j. Backward induction from y_L=0 and y_j=(e_j+64y_(j+1))/81 proves y_j≤D/17, hence z_j≥0. The exact telescoping identity is
```
z_(j+1) = q z_j − (D−e_j)/64,
Σ_(j<k) q^(−j)(D−e_j) = 64q (z_0 − q^(−k) z_k) ≤ 81·65/17.
```
All summands are nonnegative. For k=floor(τr), unweight at the last index to get Σ_(j<k) (D−e_j)=O(q^k)=O(D). Thus the whole prefix through depth τr has a bounded total error in units of D, even though a few endpoint digits can individually be far from the cap. The established cubic lower bound ensures this prefix lies inside the word.

Use the [Chebyshev first-root test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md), with n=r+1, x_1=(1−cos(π/n))/2, and Q(x)=U_r(1−2x)x_1/[n(x_1−x)] after cancellation. The test has uniformly bounded supremum and variation, and its signed integral through x_1 is half its total L¹ mass. On some fixed scaled interval immediately to the right of x_1, Q is uniformly positive: after cancellation, the limit as a function of s=n arccos(1−2x) has positive value 1/2 at s=π. Convergence there is uniform including s=π by the cancelled form.

On the grid x=j/(L−1), all signed prefix and absolute full sums differ from their integrals multiplied by L−1 by O(1), with an absolute bound independent of the cut. If the cut x_1 leaves K or more sites of the forced prefix to its right, extend the test prefix across the next K such sites. For fixed K the added sites stay in the positive scaled interval for large r, since L/n²→∞. This increases the signed test sum by at least a fixed constant times K. The total forced-digit deficit contributes only O(D) to the pairing, by the weighted estimate and the supremum bound. Outside the test prefix, bound adversarial cancellation by D times the absolute mass. Choosing K sufficiently large, these two O(D) errors are dominated and the Hasse pairing becomes strictly positive. Therefore the cut leaves at most O(1) forced-prefix sites to its right. Equivalently, (L−1)x_1≥τr−O(1), which gives the stated quadratic correction bound. The sign-profile upper proof is unchanged; this does not supply a matching second-order upper bound or a pinned-phase result.
