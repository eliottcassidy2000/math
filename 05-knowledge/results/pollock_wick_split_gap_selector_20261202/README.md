# Pollock: Gaussian channel tests and integral split-gap selectors

Write \(F(x)=(x^3-x)/6\), so \(x\ge2\) gives positive tetrahedral summands. A gap certificate has two five-term representations, with equal sums and equal square sums of their indices. This extends the [prior one-spare-term inverse](../pollock_prescribed_starting_height_20261201/README.md), which reaches any fixed gap and modular address within \(O(N^{4/9})\) of a prescribed height and gives the \(O(N^{1/3})\) improvement for a split example at gap 20.

**Results.** A finite divisor and parity test classifies exactly the positive gaps admitting a shape-changing affine line with four nonzero fixed edits. It excludes **every odd gap** in this model, not only gap 1. Every passing gap has the \(O_{h,M}(N^{1/3})\) one-sided height selector at any residue modulo \(M\), using five positive terms. An explicit infinite family passes. The first passing gap without a three-index seed is **2378**, so this faster selector works there while the previous two-spare-term improvement cannot be used there.

## 1. Why the Gaussian filter needs more than a mean

The [Wick-channel audit](../../../01-canon/theorems/THM-2631-homogeneous-wick-channel-linear-decoder-and-private-row-no-go.md) found that a single raw Gaussian row can hide several balanced modes. The Pollock analogue can be read without any limiting Gaussian approximation.

Let \(Y=X+e\), \(\sum e_i=0\), \(z=2X+e\). The square-moment guard is \(e\cdot z=0\). Move the starting indices by \(V u\), where the columns of \(V\) lie in this guard hyperplane. Then the difference of the tetrahedral sums is the literal quadratic polynomial
\[
 \Delta(u)
 =\tfrac1{24}\sum e_i^3+\tfrac18\sum e_i(z_i+2(Vu)_i)^2
 =h+\ell^{\mathsf T}u+u^{\mathsf T}Q u,
 \quad Q=\tfrac12 V^{\mathsf T}\operatorname{diag}(e)V,
 \quad \ell=\tfrac12 V^{\mathsf T}\operatorname{diag}(e)z .
\]
For a real standard Gaussian vector \(G\), the signed linear and quadratic coefficients are extracted by the first two Hermite levels:
\[
 \mathbf E[G\Delta(G)]=\ell,\qquad
 \mathbf E[(GG^{\mathsf T}-I)\Delta(G)]=2Q .
\]
Meanwhile \(\mathbf E\Delta(G)=h+\operatorname{tr} Q\), which misses the entire odd channel and all traceless quadratic channels. In positive form,
\[
 \mathbf E[(\Delta(G)-h)^2]
   =\|\ell\|^2+2\|Q\|_{\rm F}^2+(\operatorname{tr}Q)^2 .
\]
These are Wick's pairings up to degree four. They show why averaging a proposed move is weaker than proving every specialization works: both nonconstant channels have to vanish. The construction below searches for simultaneous zeros of those channels, then checks an **integral parity condition** that real Gaussian cancellation alone cannot see.

## 2. An exact finite inverse for four active sites

Call a chart admissible if four nonzero integer edits \(e_1,\ldots,e_4\) are fixed, the positive gap is constant along a line of integer index tuples, both moment guards hold, and the shape direction is not common translation. A fifth index may be copied on both sides and is not part of the test.

Let \(B_e(v,w)=\sum e_i v_iw_i\). On the hyperplane \(e\cdot v=0\) its radical is exactly the constant vector, since the diagonal form is nondegenerate and \(\sum e_i=0\). The quotient is binary. Vanishing of the quadratic and linear Gaussian channels means that the shape direction is null and the starting \(z\) is perpendicular to it for \(B_e\). In a nondegenerate binary space, the orthogonal complement of a null line is the line itself. Thus \(z\) is null too and necessarily
\[
 \sum e_i^3=24h,\qquad z_i\equiv e_i\pmod2 .
\]
The equality of edit cubes is necessary here, not in arbitrary five-term representations.

Here is a finite selector for a prescribed \(h>0\):

1. Enumerate signed ordered factors \(A B C=-8h\). Reconstruct the edits
\[
 e=\tfrac12(A+B-C,\ A+C-B,\ B+C-A,\ -A-B-C).
\]
Keep nonzero integer entries. This is exhaustive since \(A=e_1+e_2,\ B=e_1+e_3,\ C=e_2+e_3\), and \(\sum e_i^3=-3ABC\).
2. Write \(e=(a,b,c,d)\). Subtract the fourth coordinate from all \(z_i\), so the fourth is zero. On eliminating the third coordinate, nullity is
\[
 a(a+c)z_1^2+2ab z_1z_2+b(b+c)z_2^2=0.
\]
Its reduced discriminant is \(abcd\). Require a positive square, and for either sign of \(r=\sqrt{abcd}\) take the primitive integer vector proportional to
\[
 (c(-ab\pm r),\ ca(a+c),\
       -a(-ab\pm r)-ba(a+c),\ 0).
\]
The roots are distinct since all edits are nonzero, and \(a+c\ne0\) since \(h>0\). The two vectors give all rational null lines in the quotient.
3. For at least one primitive vector \(v\), its multiple \(t v\), \(t=0\) or \(1\) modulo 2, must agree with \(e-d\mathbf1\) modulo 2. This is exhaustive by primitivity and restoration of the parity of the fourth coordinate.

If the test passes, take \(z=t v+d\mathbf1\) with \(t\in\{0,1\}\), and let \(V=4v-(\sum v_i)\mathbf1\). The concrete lower four indices are \(X=w\mathbf1+(z-e)/2+uV\), the higher ones \(X+e\). Both moment guards and the gap hold for every pair of integer parameters. A large common translation makes all terms positive as long as \(|u|\) is sufficiently small relative to \(w\). Thus the selector is both necessary and sufficient in the specified model.

## 3. Every odd gap fails integrally

Assume \(h\) is odd. The four edits sum to zero, so the number of odd entries is zero, two, or four.

* If all edits are even, write \(e_i=2a_i\). The formula for the sum of cubes makes \(h\) the signed product of three pair sums of the \(a_i\). These three sums add to an even integer, so at least one is even.
* If all are odd, each of the three pair sums has 2-adic valuation at least one, and \(ABC=-8h\) forces each to have valuation exactly one. The four edits are then all congruent to the same odd \(r\bmod4\). Writing \(e_i=r+4k_i\), the zero-sum condition gives \(\sum k_i=-r\), and \(\prod e_i\equiv5\pmod8\), not a square.
* Otherwise label the odd weights \(a,c\) and even weights \(b,d\). The same pair-product formula gives \(v_2(a+c)=3\). Since \(z_4=0\) after subtracting an even fourth coordinate, \(z_1\) is odd and \(z_2\) even. In the binary equation of §2, the first term has valuation exactly three. If \(v_2(b)\ge2\), each of the other terms is divisible by 16, impossible. For \(b=2B,\ z_2=2u\), divide by 8 and reduce modulo 2. The first term is \(1\) and the other two give \(u+u^2=0\) in \(\mathbb F_2\), also impossible.

This is a parity obstruction after the signed Gaussian channels have vanished over the rationals. For example, the four weights \((-27,-8,3,32)\) formally give \(h=525\) and square product, but fail the integral parity test. The conclusion does not prohibit an odd gap in the full five-term problem; in fact the [five-active-site construction](../chanpak_pollock_moore_overnight_20261201/POLLOCK.md) already gives every gap.

## 4. A family and a case where the earlier spare-term method stops

For any odd \(k\ge3\), set \(m=(k^2+1)/2\). Take
\[
 e=(1,k^2,-m,-m),\qquad v=(k^2,-1,k,-k),\qquad
 h_k=\frac{(k^2-1)^2(k^2+1)}{32}.
\]
The seed \(z=\mathbf1\) has the correct parity. Both \(e\cdot v=0\) and \(B_e(v,v)=0\) follow by cancellation; \(24h_k=\sum e_i^3\). Center \(v\) as in §2. This gives gaps \(20,468,3600,16400,\ldots\), with all indices and edits integral. (There is no claim that all these gaps need this method.)

A different passer is \(h=2378\). Explicitly,
\[
 \begin{aligned}
 X&=(w-42,\ w+57,\ w+17,\ w)+u(-13,11,-69,71),\\
 Y&=X+(100,-98,-18,16).
 \end{aligned}
\]
The [three-site factor test](../pollock_prescribed_starting_height_20261201/README.md) checks all upper-root triples of product \(2h\) after translating one lower root to zero. At \(2h=4756\) none pass: if the three upper roots are \(a,b,c\), it tests that \(2(a^2+b^2+c^2)-(a+b+c)^2\) is a square and the lower roots have integral parity. Thus a two-spare-term route for that gap is unavailable. Exact replay verifies that 2378 is the first gap passing the split test but failing the triple test. The passing gaps through 500 are
\[
20,70,90,160,168,252,272,300,306,308,330,378,420,468.
\]

## 5. Turning a split direction into a closer five-term height

Fix any passing gap, a modulus \(M\), and a residue \(r\bmod M\). Set \(P(w,u)=\sum_{i=1}^4 F(X_i)\) and add a common positive fifth term \(F(s)\). At \(u=0\), the [earlier two-variable congruence lemma](../pollock_prescribed_starting_height_20261201/README.md) for four translated summands and one filler yields progressions for \(w,s\) on which \(P(w,0)+F(s)\equiv r\bmod M\). Its proof applies to the actual offsets here: recenter the four translates modulo primes \(p\ge5\) and use the leading coefficients \(1,4\), and at primes 2 and 3 lift through the filler. Take \(u\) a multiple of \(L=M\gcd(M,6)\) so the address is unchanged.

First take the largest s in its progression leaving room for a fixed positive baseline \(P(w_0,0)\). Then take the largest w in its progression with \(P(w,0)+F(s)\le N\). The remaining slack is \(O_{h,M}((1+w)^2)\), and \(w=O_{h,M}(N^{2/9})\), by the two cubic inversions. Centering ensures \(\sum V_i=0\), so exact expansion gives
\[
 P(w,u)-P(w,0)=w(Au+Bu^2)+O_h(u+u^2+u^3),
 \qquad B=\tfrac12\sum V_i^2>0 .
\]
Here \(A=\sum_i ((z_i-e_i)/2)V_i\); reverse \(V\) if needed to make \(A\ge0\). The error is a fixed polynomial of degree at most three in u with zero constant term. For w large, on \(0\le u\le C\sqrt w+L\) the L-step increments are positive, of order at most \(O_{h,M}(w^{3/2})\), and the correction at the right end exceeds the remaining slack for a sufficiently large fixed C. Indeed its main term is at least \(BC^2w^2\) while the cubic error is only \(O_{h,M,C}(w^{3/2})\). All eight edited entries and the shared fifth entry remain positive in this range. Stop at the last allowed u from below. Bounded w can use \(u=0\). Altogether
\[
 H\equiv r\pmod M,\qquad 0\le N-H=O_{h,M}(N^{1/3}),
\]
with **exact** gap h and five terms on each side. This is a starting-height approximation, not an exact representation of an arbitrary prescribed N.

At \(N=10^{20}+1\), the gap-2378 chart with \(w=32652,\ u=3,\ s=8434326\) gives \(H=99{,}999{,}999{,}999{,}514{,}041{,}777\); the matched upper total is \(99{,}999{,}999{,}999{,}514{,}044{,}155\).

## Next step

To improve the odd-gap inverse, the parity proof says not to search a bigger bank of four fixed edits with a null line. A genuinely different chart is needed: variable edits on at least one flank, or five active coordinates. The Gaussian channels still give a compact exact test in the latter case, but the three-dimensional quotient no longer forces the base point itself onto the null line. Unlike the split construction, neither direction presently gives an exact inverse for arbitrary height.

Run `node replay.js` to reproduce the census, the 2378 minimality within these two tests, and the example heights.
