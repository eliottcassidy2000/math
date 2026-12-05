# Two-gap Hamiltonian counts, ABC Ferrers parity, and the leg of the fork

This develops the [exact 23-anchored three-run tournament fork](https://github.com/eliottcassidy2000/math/blob/84d09e79cb59583bd3233f9ecbf8bebfba0f8fee/05-knowledge/results/chanpak_exact_three_run_offset_20261205/README.md) using the [ABC Ferrers cursor](../colored_ferrers_recursion_20261203/WORD.md), the [Fano clock](../six_tutte_collatz_20261116/SIX.md), the [level-11 comparison](../level11_prime_area_2_3_11_20261204/README.md), and the [two primitive triangles of odd leg 21](../two_21_leg_triangles_hexagonal_pell_20261203/README.md).

## 1. Four exact gap channels, three nonzero directions

Write \(X=2^k,Y=2^\ell\), so \(H=AXY+BX+CY+D\). The four marks \((1,i,j)\) for \(i,j\in\mathbb F_2\) are the four points off a line in the Fano plane. They label the four channels \(D,BX,CY,AXY\), respectively, in bit order \(00,10,01,11\). The three points on the removed line label the three ways to pair the four marks: change one gap, change the other, or change both. This is an incidence dictionary, not an identification of the integer coefficients with bits. In particular the four monomials keep their separate integer weights.

At a fixed address \(X,Y\), the four corner values at \((X,Y),(2X,Y),(X,2Y),(2X,2Y)\) give the exact integer measurements
\[
\Delta_X H=AXY+BX,\qquad \Delta_Y H=AXY+CY,\qquad
\Delta_X\Delta_Y H=AXY .
\]
Subtracting the mixed measurement yields each separate channel, then subtracting all three from \(H\) yields \(D\). The determinant of the \(2\times2\) table is \(XY(AD-BC)\), so the gaps factor multiplicatively precisely when \(AD=BC\) (rank at most one). The axis-swap defect is \((B-C)(X-Y)\). These are distinct tests. A fixed offset edit changes no first or mixed difference but generally changes the factorization defect.

These measurements are also a physical rectangle construction. For the verified boards at fixed inner run, shift the origin to \(X=Y=2\), writing \(x=X/2-1,y=Y/2-1\). Each board is \(h_{00}+h_{10}x+h_{01}y+h_{11}xy\) with positive coefficients. Its row can be built from a fixed strip, two one-direction strips, and repeated rectangles attached only when both gaps are used. Canonical Zeckendorf cuts must be normalized across their joins. In the unshifted coordinates some coefficients are negative and cannot be interpreted as disjoint positive piles.

## 2. The actual ABC word has a Fano plane

Let \(P(n)\in\mathbb F_2^3\) be the parity of the three letter counts \((A,B,C)\) in the prefix of length \(n\) of the canonical stripe \(CABCACABCABCACABC\ldots\). These are letter counts of the physical row, not counts of digits with index mod 3. For a standard Zeckendorf block of length \(F_i\), the Parikh vector is that of \(\sigma^{i-2}C\), where \(\sigma(C)=CA,\sigma(A)=B,\sigma(B)=CA\). The vectors at \(i=2,3,4,5\) are
\[
001,\ 101,\ 111,\ 010 .
\]
From \(i=5\) the block recurrence is Fibonacci concatenation, so \(101,111,010\) cycle for \(i\ge3\). They form a Fano line. The \(F_2\) block has vector \(001\) off this line; selecting it changes the affine coset. Both cosets are attained, since arbitrarily large indices in each of the three phases can be selected with or without \(F_2\). This gives all seven Fano points and the zero state from the actual three-letter data, not a numerical coincidence. Separately, the four *odd-length* states form another affine quartet, the coset cut out by the sum of the three letter-count parities being 1.

Here is a constant-size evaluator. Write \(\alpha=1/\varphi\), \(L_n=\lfloor(n+1)\alpha\rfloor\), \(q_n=n+L_n\), and \(d_n=1+L_n-L_{n+1}\). The shifted Zeckendorf sum \(\sum_i d_i F_{i+1}\) equals \(q_n\) by the [Beatty shift identity](../colored_ferrers_recursion_20261203/WORD.md). The indicator of \(F_2\) is \(d_n\): the next letter is A exactly at a Beatty position \(\lfloor j\varphi^2\rfloor\), and \(1/\varphi^2=1-\alpha\). Combining the block vectors,
\[
P(n)=(q_n,\ n+d_n,\ q_n+d_n)\pmod2 .
\]
Exact evaluation needs only integer square root: \(L_n=(\lfloor\sqrt{5(n+1)^2}\rfloor-(n+1))\mathbin{//}2\). Thus no row expansion is required. On the two-gap table, color signatures are evaluated *after* adding all four channels. They are not additive across arbitrary joins; a carried join can alter the parity of a letter count even when the length and the exact polynomial identity are unchanged.

## 3. Which Fano corners the two branches hit

For every integer \(m\ge0\), put \(N_0=23+4m,N_-=23+6m,N_+=25+6m\). The two targets always have different ABC signatures. Via the formula above, an odd \(n\) has a signature determined injectively by \((L_n\bmod2,d_n)\). On moving from \(n\) to \(n+2\), the Beatty count either grows by one (the first bit changes), or grows by two. In the latter case the first increment is one, and the fractional part after the two jumps is less than \(2\alpha-1<1-\alpha\); the next increment is zero. So the second bit changes. The center can nevertheless coincide with either target. That is a marked distinction, unavailable from odd/even alone.

The full exact classification has 30 ordered signature triples. Over all \(m\ge0\), natural densities are:

| Pattern | Density |
|---|---:|
| Three different corners | \((17-23\alpha)/6=0.4642030431\ldots\) |
| Center equals lower | \((1+\alpha)/6=0.2696723315\ldots\) |
| Center equals upper | \((-6+11\alpha)/3=0.2661246254\ldots\) |

For a reproducible exact partition, take \(x=\{m\alpha/2\}\). For a row \(n=am+b\), write \(J_c(x)=\lfloor2ax+c\alpha\rfloor\), for \(c=b+1,b+2\); the two signature bits are \(J_{b+1}\bmod2,\,1+J_{b+1}-J_{b+2}\). The common partition consists of 0, 1 and the internal cuts \((j-c\alpha)/(2a)\) for \((a,b)=(4,23),(6,23),(6,25)\). It has 65 intervals. Sort cuts and evaluate the midpoints, then add the lengths by pattern. The scaled length pairs, in units of \((1,\alpha)/24\), are \((68,-92),(4,4),(-48,88)\), respectively. The irrational rotation supplies the natural densities. None of these densities is claimed along the sparse constructed tournament subfamily.

The actual boards already exhibit all three patterns: the parameter triples \((k,\ell,t)=(1,1,9),(1,2,10),(1,2,9)\) give, respectively, \((001,010,111),(111,111,010),(001,100,001)\). This disproves a universal rule that the common slope ratio forces all three corners distinct. When distinct, the fourth corner is their bitwise XOR. When the center collides with one branch, it is still possible to distinguish the targets without adding a parity measurement.

## 4. The primitive triangle is inside the *two gains*

Let \(g=N_--N_0=2m\), so the other gain is \(g+2\). Their arithmetic mean \(u=g+1=2m+1\) and half their product \(v=g(g+2)/2=2m(m+1)\) give the primitive triangle
\[
(u,v,v+1)=\bigl(2m+1,\ 2m(m+1),\ 2m(m+1)+1\bigr),\qquad m\ge1.
\]
Indeed \(u^2=1+g(g+2)=1+2v\); the Euclid parameters are the **halved gains**, \(m+1,m\). The proof is independent of the anchor 23; it only uses the two gains separated by 2. The center and its two targets themselves cannot be sides of a right triangle: \(N_+^2-N_-^2\) is divisible by four and \(N_0^2\) is odd.

A direct reverse readout uses the pivots \(21,20,22\):
\[
(N_0-21,N_--20,N_+-22)=(2u,3u,3u).
\]
This ties the exact integer fork to the old odd-leg clock. Tripling \(u\) corresponds to \(m\mapsto3m+1\) and to \(v\mapsto9v+4\), not to tripling the geometric angle. In particular \(m=3\to10\) sends odd leg \(7\to21\), triangle \((7,24,25)\to(21,220,221)\), and fork \((35,41,43)\to(63,83,85)\). Their consecutive-leg sums are \(7^2=49,21^2=441\). The small fork thus meets the actual 41–42–43 bridge. Its ABC signatures are \((100,010,001)\); the leg-21 fork gives \((010,010,001)\). The projective signatures behave differently under the same arithmetic scaling.

Likewise \(m=1,2,7\) recover the odd legs \(3,5,15\) with triangles \((3,4,5),(5,12,13),(15,112,113)\). On these examples the map does not decide which Moore graph exists. The other leg-21 triangle, \((21,20,29)\), comes from Euclid parameters \(5,2\), or the coprime split \(21=3\cdot7\). It is a different branch, not a second reading of the same two gains. The even leg handoff from 20 to 220 multiplies by 11, in agreement with the older level-11 and hexagonal analysis. The fork arithmetic does not itself rule out the Chan–Pak gap counts or show unrestricted target coverage.
