# Three distinct targets distinguish the two Pollock node types

2026-12-10 · Lagrange

**PROVED.** The split and nonsplit node laws have identical centered covariance at every depth, but their **three-point kernel at distinct targets** always distinguishes them, even if the parity of the target-ball radius is not known in advance. Depth at most two suffices. The formula below gives the complete finite-depth kernel, including repeated targets.

This takes the [two-point blindness calculation](https://github.com/eliottcassidy2000/math/commit/6f4e00fb85835dd3638dc6054db4819f8da48a8f) literally as a missing phase-retrieval test. One-point skewness already distinguishes the limiting laws; the new test is a joint readout on separated target classes, and avoids taking any limit of the observation depth.

## Set-up

Use \(r=1/p\) for \(p>3\), and \(D_j(x)=1_{p^{j+1}\mid x}-r1_{p^j\mid x}\) on Haar \(\mathbf Z_p\). The centered count on a ball of depth \(s\), observed through \(K\) further digits, has the form
\[
 X(x)=\sum_{j<K}\epsilon_j D_j(x),\qquad
 \epsilon_j=1\ \text{(split)},\quad
 \epsilon_j=(-1)^{s+j+1}\ \text{(nonsplit)} .
\]
For any sign sequence, denote its sign-free covariance at depth \(k\) by
\[
 C_k(d)=
 \begin{cases}r-(1+r)r^{d+1}, &d<k,\\ r(1-r^k), &d\ge k.\end{cases}
\]
Treat distance valuations at depth \(K\) as clipped at \(K\). The three valuations for the three target centers have the form \(d,d,e\) with \(d\le e\) by ultrametricity.

## The kernel depends on the two branch depths

Put
\[
 A_j=(1-r)\sum_{i<j}\epsilon_i,\quad P_j=r(1-r^j),\quad
 M_d=\sum_{j<d}(1-r)r^{j+1}\bigl(3A_j+\epsilon_j(1-2r)\bigr).
\]
If \(d=K\), all targets are the same at this precision, and the kernel is \(M_K\). Otherwise the kernel is
\[
 \mathbb E[X(x+a)X(x+b)X(x+c)]
 =M_d+A_d\bigl(2C_K(d)+C_K(e)-3P_d\bigr)+r^d\epsilon_d
 \begin{cases}
 2r^3, & e=d,\\
 -r^2\bigl(1-2r+C_{K-d-1}(e-d-1)\bigr), & e>d .
 \end{cases}
\]

To see the prefix terms, split each copy of \(X\) into the common prefix through level \(d-1\) and its tail. The tails have conditional mean zero on every depth-\(d\) class, and their support is the one common parent class. There the prefix is the constant \(A_d\). Its variance is \(P_d\); its third moment is \(M_d\) by adding one martingale difference at a time. On the support of \(D_j\) the previous prefix is \(A_j\), and the new increment contributes \(3A_j\,\mathbb E D_j^2+\epsilon_j\mathbb E D_j^3\). This gives precisely the stated sum.

Inside the common parent, each tail starts as \(\epsilon_d(I-r)\), where \(I\) selects its marked child. If the three children differ, the centered indicator product has mean \(2r^3\); deeper tails cannot overlap and any single deeper term averages to zero on its own child. If exactly two share a child, the indicator term has mean \(-r^2(1-2r)\). The only surviving deeper product is the covariance of the two close tails in their shared child, times the outer tail's constant \(-r\epsilon_d\) there. The probability of that child is \(r\) inside the parent, and its depth-shifted covariance is \(C_{K-d-1}(e-d-1)\). Finally multiply by the parent mass \(r^d\).

## A three-target witness at depth two

Let \(d_*=0\) when \(s\) is even and \(d_*=1\) when \(s\) is odd. This is the first layer where the nonsplit sign is negative. Take distinct centers \(0,p^{d_*},2p^{d_*}\) at any depth \(K\ge d_*+1\). They are equilateral at valuation \(d_*\). Every common-prefix term, and every covariance term in the formula, agrees between the two types. The residual term has opposite sign: the split kernel exceeds the nonsplit kernel by \(4r^{d_*+3}\). Thus depth one or two suffices according to parity. More generally, isolating a single martingale layer and using the same equilateral test reads its sign directly, whereas any covariance remains invariant under all such signs.

This compares the two local normal forms and their translated counts at the same formal prime; it does not say that one arithmetic prime must supply both types, or that a three-point signature determines a global Pollock representation.
