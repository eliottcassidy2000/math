# The exact lag cost of resolving two volume sheets at any Fermat factor

The [consecutive-volume test](https://github.com/eliottcassidy2000/math/blob/2652b3e99f40300a4a754eddd3b64e485cccf839/research/berggren-fermat-factor-volume-dyadic-clock-and-next-digit.md) extends to **every positive lag**, and the resulting depth has an exact closed form. The first useful normalized digit of the delayed volume (digit one is reduction mod \(p\)) is
\[
1+e+v_p(5)+v_p(2^\ell-1),
\]
for lag \(\ell\), with \(p\mid F_k\) and \(e=v_p(F_k)\). At all earlier digits, even exact present volume cannot distinguish the two limiting sheets. The result concerns the two genuine local phase closures, not an assertion that different positive integers have identical infinite \(p\)-adic expansions.

## Inversion exposes the full branch defect

Set \(V(m)=4m(m+1)(m-1)^2\), \(W=V/p^{2e}\), \(r=2^\ell\), and \(h=v_p(r-1)\). For the current exact volume, let \(m'\) be the unique other sheet with \(W(m')=W(m)\) and opposite residue of \((m-1)/p^e\). Both are in \(1+p^e\mathbf Z_p\), at exact distance \(e\) from 1. The identity
\[
V(m^{-1})=m^{-5}V(m)
\]
shows that \(m^{-1}\) already has the correct branch residue. On that residue ball, \(W\) is an isometry in the normalized coordinate \((m-1)/p^e\): its first term is \(8u^2\) with unit derivative on either nonzero residue. Combining this with LTE for \(m^5-1\) gives
\[
v_p(m'-m^{-1})=2e+v_p(5).
\]
Thus the actual deck transformation is inversion with one strictly deeper correction.

Now put \(R_r(m)=V(m^r)/V(m)\). It is a unit on the relevant parent balls and
\[
R_r(m^{-1})=m^{-5(r-1)}R_r(m).
\]
So the difference between \(R_r(m^{-1})\) and \(R_r(m)\) has *exactly* valuation \(e+v_p(5)+h\). Replacing inverse by the actual companion \(m'\) cannot cancel it, because \(R_r\) is Lipschitz with valuation gain \(h\) on \(1+p^e\mathbf Z_p\). For completeness, use
\[
R_r(m)=m^{r-1}\frac{m^r+1}{m+1}
  \left(1+m\frac{m^{r-1}-1}{m-1}\right)^2 .
\]
Every denominator shown is either a unit or removable. The power \(m^{r-1}\) has gain \(h\) by LTE. The middle factor is \(1+m(m^{r-1}-1)/(m+1)\), also with gain \(h\). For the removed quotient expand \(\sum_{j\ge1}\binom{r-1}{j}(m-1)^{j-1}\). The constant has valuation \(h\); each varying term gains at least \(h-v_p(j)+(j-2)e\ge h\) for \(j\ge2\) and odd \(p\). The quotient itself is divisible by \(p^h\), so multiplication by \(m\) does not change that Lipschitz bound. Products and squares of integral values retain the gain. Therefore \(v_p(R_r(m')-R_r(m^{-1}))\ge2e+v_p(5)+h\), which is strictly larger. Since the present \(W\) is identical and a unit for the pair, the valuation of the difference of delayed normalized volumes is exactly \(e+v_p(5)+h\).

## Which delays are costly?

The order of 2 mod \(p\) is \(2^{k+1}\). Consequently \(h=0\) unless \(2^{k+1}\mid\ell\), in which case \(h=e+v_p(\ell)\). At 641 this means the second normalized digit always works except at multiples of 64; lag 64 needs the third, and lag \(64\cdot641\) needs the fourth. At \(p=3\), the formula becomes digit 2 for odd lags and digit \(3+v_3(\ell)\) for even lags, exactly the [ternary law](https://github.com/eliottcassidy2000/math/blob/68cb36008f5da465a5d8ae81af1cb926384e2963/research/berggren-two-rung-volume-ternary-sharp-lag.md). The extra \(v_p(5)\) is the asymmetry weight of the marked volume, not a primality feature. This argument neither assumes a Fermat factor is the whole number nor draws any conclusion about the global orientation twist.
