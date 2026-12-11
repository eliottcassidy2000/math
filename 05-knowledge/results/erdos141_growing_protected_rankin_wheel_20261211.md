# The protected Rankin wheel for a growing number of marks

Let \(A\subseteq[0,X]\cap\mathbb Z\) be any admissible pattern of \(k\) marks, where admissible means that \(A\bmod p\) omits at least one class for each prime. Write \(L=\log X,\ L_2=\log L,\ L_3=\log L_2\). Assume \(\log(k+1)=o(L L_3/L_2)\). The [fixed-pattern Rankin construction](https://github.com/eliottcassidy2000/math/commit/f2473deef4adc3063d1bd751d253d0b94a611cb4) extends to a full wheel cutoff
\[
 B\le (1+o(1))\,\frac{X L_2\bigl(L_2+\log(k+1)\bigr)}{L L_3}.
\]
Uniformity holds in the marked positions, for \(k\) in the stated range (equivalently along every such sequence). In particular, for \(k\le(\log X)^A\) with fixed \(A\ge0\), the leading multiplier on the fixed-\(k\) cutoff is at most \(1+A\).

**Application to progressions of unbounded length.** Every admissible \(k\)-term arithmetic progression has \(p\mid d\) for each \(p\le k\), so \(\log d\ge\vartheta(k)=(1+o(1))k\) if \(k\) grows. With \(X=(k-1)d\), such progressions automatically have \(k\le(1+o(1))\log X\). Thus one absolute multiplier, \(2+o(1)\), protects all the marks and forces all gaps composite, even with the number of marks growing as fast as admissibility allows. This is only a CRT covering statement.

## What needs to grow with \(k\)

Use the fixed-pattern construction with
\[
 t=L/\sqrt{L_2},\quad w=(k+1)L L_2,\quad
 \log z=\frac{L L_3}{(1+\delta)L_2},\quad Y=B/L_2
\]
for a small fixed \(\delta>0\). Choose a shift \(c\le\prod_{p\le t}p=X^{o(1)}\) for which no \(c+a\), \(a\in A\), is divisible by a prime through \(t\). Admissibility gives this directly by CRT, even when \(k>t\). Reserve \((w,z]\) for the random classes and run the default \(h=-c\bmod p\) whenever allowed for the other primes through \(Y\).

For large \(X\), \(t<w<z<Y<B\), \(Y^2>2X\) and \((X+c)/Y<t\). Therefore a surviving \(c+h\) is either prime above \(Y\), \(z\)-smooth, or divisible by a default-forbidden prime above \(z\). The smooth estimate in [Ford–Green–Konyagin–Maynard–Tao](https://arxiv.org/pdf/1412.5029#page=9) gives \(o(X/L)\) smooth values just as before. The enlarged bad-factor pool is still \(o(X/L)\): the product \(\prod_{a\in A}(c+a)\) has logarithm \(O(k L)\), giving at most \(O(X k L/(z\log z))\) multiples in the interval from its prime factors above \(z\). Here \(k=z^{o(1)}\). The full initial pool has at most \((1+o(1))X/L\) entries.

For any particular unmarked \(h\), the product of its nonzero differences from \(A\) has logarithm at most \(kL\). Hence reserve primes at which its class is forbidden have reciprocal sum at most \(kL/(w\log w)=o(1)\), uniformly. The reserve lowers expected survivors by a factor at most \((1+o(1))\log w/\log z\). This gives at most \((1+\delta+o(1))X L_2(L_2+\log(k+1))/(L^2 L_3)\) leftovers for some choices, since \(\log w=L_2+\log(k+1)+O(L_3)\).

Finally each leftover \(h\) forbids at most \(k\) finishing primes in \((Y,B]\), one factor for each \(|h-a|\le X<Y^2\). Taking \(B\) with any fixed multiplier \(1+\epsilon>1+\delta\) makes the available stock exceed demand by more than \(k\): the stock has order \(X^{1-o(1)}\), while \(k=X^{o(1)}\). Assign distinct finishing primes greedily. Since \(\epsilon>0\) was arbitrary, this proves the limsup bound claimed above.
