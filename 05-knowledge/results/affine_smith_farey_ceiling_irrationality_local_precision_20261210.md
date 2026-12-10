# A Smith ceiling’s local precision reads the irrationality exponent

December 10, 2026. Complements Gauss's [global fixed/adaptive gauge theorem](affine_smith_farey_ceiling_logarithmic_measure_20261210.md). The canonical measure on the exceptional ceilings has a pointwise precision spectrum: the bad sides of an irrational address are measured exactly by its rational approximation exponent. This is a refinement of the bounded-continued-fraction golden case, not a restriction to it.

Work in one unit density band, written \(0<x<1\) after subtracting an integer part. Put
\[
 C(x)=(1-p^{-1})\sum_{j\ge1}\lceil jx\rceil p^{-j},\qquad
 \nu=C_*(\mathrm{Leb}_{(0,1)}).
\]
For irrational \(x\), let \(\mu(x)\in[2,\infty]\) be its irrationality exponent, the supremum of \(\eta\) such that \(|x-a/b|<b^{-\eta}\) for infinitely many reduced rationals. Set \(z=C(x)\). Then
\[
 \liminf_{\epsilon\downarrow0}
 \frac{\log (1/\nu(B(z,\epsilon)))}{\log\log(1/\epsilon)}
 =1+\frac1{\mu(x)-1},\qquad
 \limsup_{\epsilon\downarrow0}
 \frac{\log(1/\nu(B(z,\epsilon)))}{\log\log(1/\epsilon)}=2.
\]
Use \(1/\infty=0\). Thus every irrational of exponent two has logarithmic local dimension two in this measure, whether or not its partial quotients are bounded. Liouville addresses have subsequences of logarithmic local dimension one, while still returning to two.

## The cell readout

For \(x<y\), let \(N\) be the smallest denominator of a rational in \([x,y)\). The first changed ceiling in the series is exactly at \(N\), with no cancellations, and
\[
 c_p p^{-N}\le C(y)-C(x)\le C_p p^{-N}.
\]
For the upper bound use \(y-x\le1/(N-1)\) when \(N>1\) because the grid of denominator \(N-1\) was missed, and sum \(O(1+j/(N-1))p^{-j}\) starting at \(N\); \(N=1\) is immediate. Thus the preimage of \(B(z,p^{-N})\) is sandwiched between the Farey cells of orders \(N+K\) and \(N-K\) containing \(x\), for a fixed \(K\) depending only on \(p\), up to endpoints of measure zero. If the adjacent endpoint denominators are \(b_N,d_N\), the cell has length exactly \(1/(b_Nd_N)\) and \(N<b_N+d_N\le2N\). Additive shifts of \(N\) do not change the extrema of \(\log(b_Nd_N)/\log N\): the cell lengths are monotone and subsequences can be shifted by the same fixed amount in the two sandwich bounds. Monotonicity also passes from radii \(p^{-N}\) to all radii, since consecutive log-scales have ratio tending to one. So it suffices to compute those denominator extrema.

## All approximation exponents

Write \(b\le d\) for the two denominators at order \(N\); then \(d>N/2\). The smaller-denominator endpoint satisfies \(|x-a/b|\le1/(bd)<2/(bN)\), and \(b\to\infty\) since \(x\) is irrational. For finite \(\mu=\mu(x)\) and any \(\eta>\mu\), eventually \(|x-a/b|\ge b^{-\eta}\), hence \(b\ge (N/2)^{1/(\eta-1)}\). Thus the lower exponent is at least \(1+1/(\mu-1)\). For \(\mu=\infty\) the unconditional factor \(d>N/2\) gives the bound of 1.

For each \(2<\eta<\mu(x)\), there are infinitely many \(a/b\) with \(\Delta=|x-a/b|<b^{-\eta}\). Take \(N=\lfloor(2b\Delta)^{-1}\rfloor\). For large \(b\), \(N>b\). Any distinct \(c/d'\) between \(x\) and \(a/b\) has \(|c/d'-a/b|\ge1/(bd')\), so it cannot have denominator at most \(N\). Consequently \(a/b\) is a Farey neighbor at order \(N\), and the other denominator is at most \(N\). This gives a subsequence with exponent at most \(1+1/(\eta-1)+o(1)\). Let \(\eta\uparrow\mu(x)\), including infinity. When \(\mu(x)=2\) the preceding lower bound and the universal upper bound 2 already suffice.

Finally, if \(a_j/q_j\) and \(a_{j-1}/q_{j-1}\) are successive continued-fraction convergents, the convergent \(a_j/q_j\) and the first next intermediate fraction \((a_j+a_{j-1})/(q_j+q_{j-1})\) bound \(x\) on opposite sides. This follows by writing the next complete quotient as \(\alpha>1\) and using \((\alpha a_j+a_{j-1})/(\alpha q_j+q_{j-1})\). Their determinant is 1, so at Farey order \(N=q_j+q_{j-1}\) they are adjacent. Both denominators are at least \(N/2\), yielding the upper exponent 2 on that subsequence. This produces scale-by-scale control from the same exact floor and denominator structure as the global staircase.
