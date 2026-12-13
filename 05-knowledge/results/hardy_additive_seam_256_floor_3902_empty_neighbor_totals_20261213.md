# Empty-neighbor totals raise the unrestricted 256-row seam floor to 3902

The [empty-direction proof](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f) and [independent clique-cap proof](https://github.com/eliottcassidy2000/math/commit/cbe82d09d65583983f7c21ef8d6495adb5d7168e) close the 128-row optimum at 960. The first gave 3896–3968 at 256 rows. Its empty-direction method extends to **3902–3968** by summing intersection bounds instead of requiring a large sum-free set to lie in an affine half. No attainment at 3902 is claimed.

Let \(M\) be the bad-pair total, \(m_d\) the bad count in nonzero direction \(d\), and \(\ell\) the linear directional parity. Apply the cited incidence and Walsh formulas with \(q=256\) and half floor \(H=960\):
\[
  2m_d\ge3940-M\quad(m_d>0),\qquad
  m_d\le M-3840,\qquad m_d\equiv\ell(d)\pmod2.
\]
Only the even candidates 3896, 3898, 3900 remain below 3902. For all three, let \(E=\{d\ne0:m_d=0\}\). The unrepaired binary evaluation multiset has effective length \(A\), and a direction in \(E\) gives weight \(W_0=32(M-3840)\). The cited heavy-word argument makes \(E\) sum-free whenever \(3W_0-2A>0\); here the difference is \(120960-31M>0\) throughout the three candidates.

If \(\ell\ne0\), all 128 odd directions contribute at least 21 each, and every occupied even direction at least 20. There are thus at most \(\lfloor(3900-128\cdot21)/20\rfloor=60\) occupied directions in the parity kernel. It contains at least \(127-60=67\) elements of \(E\), more than the maximum 64 of a sum-free set in that kernel (translate by one of its elements). So \(\ell=0\).

For each occupied direction let \(I_d=|E\cap(E+d)|\). Each \(e\) in this intersection forces translation invariance by \(e\) of the bad endpoints in direction \(d\): on the corresponding two-plane all four comparisons in directions \(e,e+d\) are good, so the two other bits agree by plane parity. The span of these \(e\) acts freely on the endpoint set, of size \(2m_d\). Hence
\[
 I_d\le 2^{v_2(2m_d)}.
\]
All occupied counts are even and lie between 20 and 60. On these 21 values the following elementary bound holds:
\[
  2^{v_2(2m)}\le 8+\frac{14}{3}(m-20).
\]
For \(20\le m\le30\) the powers are \(8,4,16,4,8,4\); for \(32\le m\le60\) they are at most 64, and the right side is already 64 at 32.

Let \(e=|E|\) and \(s=255-e\). Because \(E\) is sum-free, every ordered pair of distinct elements of \(E\) sums to an occupied direction. Therefore
\[
  e(e-1)=\sum_{d:\,m_d>0} I_d
  \le 8s+\frac{14}{3}(3900-20s)
  =\frac{256}{3}e-3560 .
\]
The resulting inequality \(3e^2-259e+10680\le0\) is impossible, since its discriminant is negative. This excludes all three candidates independently of the binary cap theorem in this last step. The established 3968 pullback is unchanged.

The summation identifies the new obstruction: a candidate can arrange many local periods or very few small-direction errors, but its number of occupied directions and total error budget prevent both at once. At 3902 the heavy-word difference is negative, so the argument cannot assume that every sum of two distinct empty directions is occupied.
