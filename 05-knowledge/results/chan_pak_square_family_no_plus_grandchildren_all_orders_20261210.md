# Moving the insertion seam never restores the plus grandchild of a square parent

December 10, 2026. The [common square parents](https://github.com/eliottcassidy2000/math/commit/4773c95a46d05b92cb8b0b8052e2d5d6739b5d67) admit both \(2H\pm1\) at one seam. A [finite scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796896804838119) found no further plus child for either specified word even after moving the seam. This is true at **every parameter**, with no enumeration. Moreover the entire repeated minus ray from those parents continues to have no plus step anywhere.

This is a statement about adding one backbone vertex in the same one-outlier presentation. It does not exclude an added old-arc reversal, a different presentation of the same count, or a different tournament family.

## One monotone crossing test

In the [one-outlier insertion formula](chan_pak_one_outlier_near_child_sparsity_20261210.md) use normalized word \(W=UV\); let \(a\) be the last bit of U and \(b\) the first bit of V, with endpoints interpreted as zero. The zero-insertion defect is
\[
 \delta=H(U0V)-2H(W)=Q(V)+J(V)+2ab-H(U).
\]
As the seam moves one step forward across a zero, \(\delta\) is unchanged. Across a one, write \(V=1V'\), let \(b'\) be the first bit of \(V'\), and let G be the prefix register. The drop in \(\delta\) is
\[
          G+N(V')+a-b' >0
\]
because \(Q(1V')-Q(V')=N(V')\), \(J(1V')-J(V')=b'\), and the prefix count grows by \(G-a\). The initial zero forces \(G\ge2\) when crossing such a one. Thus to rule out \(\delta=+1\), it suffices to exhibit one crossing whose consecutive levels jump from greater than one to zero or below. Insertion of a one in the original word is zero insertion in its reverse-complement.

## The two children, and the complete minus ray

Write \(r\ge1\), \(D=2^r\). The square parent's word is \(0\,1^r\,0^3\,1\,0^r\,1\), with \(H=(4D+3)^2\). Its minus child lies on the ray
\[
      W_\ell=0\,1^r\,0^\ell\,1\,0^r\,1,\qquad \ell\ge4.
\]
On \(W_\ell\), immediately after the last leading one the defect is \(-1\): the suffix has two marks at distance \(r+1\), giving \(Q+J=D\), while the prefix has count \(D+1\). Just before crossing that leading one the defect was greater than 1, since the drop formula there includes the large positional weight of the last one. Thus there is no zero plus step, and the sole zero minus location up to the intervening zeros extends the same gap \(\ell\).

The reverse-complement of \(W_\ell\) is \(0\,1^r\,0\,1^\ell\,0^r\,1\). In its run of \(\ell\) consecutive ones, put the seam after j of those ones, \(1\le j<\ell\). A direct evaluation gives
\[
 \delta(j)=(D+1)2^{\ell-j}-(2D+1)2^j-1.
\]
Indeed the prefix \(0\,1^r\,0\,1^j\) has count \((2D+1)2^j-D+1\). The suffix \(1^{\ell-j}0^r1\) contributes \((D+1)2^{\ell-j}-D-2\) to \(Q+J\), and the boundary adds 2. For \(\ell\ge4\), the values at j=1 and \(j=\ell-1\) bracket both near levels strictly, so monotonicity excludes any seam outside this run. Inside, \(\delta(j)=-1\) would require equality of two distinct odd coefficients times powers of 2, which is impossible. For \(\delta(j)=1\), the difference of the two terms must be 2. Positivity requires \(\ell-j>j\), and the 2-adic valuation of the difference is then j. Hence j=1, and the resulting equality \((D+1)2^{\ell-2}=2(D+1)\) gives \(\ell=3\), outside the ray. In fact this is exactly the original square parent's plus seam. So for every \(\ell\ge4\) the only near child available to this ray word is the next word \(W_{\ell+1}\), with count \(2H-1\).

The square parent's plus child is
\[
      Z=0\,1^r\,00\,1\,0\,1\,0^r\,1.
\]
In Z, across the first one after the pair of zeros, the consecutive defect levels are \(4D+1,-4D-5\). Before the one, \(Q+J=5D+2\) from suffix \(1\,0\,1\,0^r1\) and the prefix count is \(D+1\). After it, the remaining suffix contributes D and the prefix count is \(5D+5\). The boundary correction is zero on both sides. The reverse-complement is \(0\,1^r\,0\,1\,0\,11\,0^r1\). Across the isolated one after the first gap its levels are \(10D+7,-1\): the pre-consumption suffix \(1\,0\,11\,0^r1\) contributes \(11D+8\), and afterwards \(11\,0^r1\) contributes \(3D+2\) against prefix count \(3D+3\). Again there is no boundary correction. Both sequences therefore skip +1. Only the second has a minus step, read back as insertion of a one into Z.

This locks the failure to iterate onto the arithmetic of the whole moving seam: even changing positions cannot undo the 2-adic obstruction on the minus ray, or the two large crossing jumps on the plus child. The previously found 483 repair works precisely by leaving the one-outlier seam model.
