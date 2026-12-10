# Sharp fixed probes with one bit of denominator

December 10, 2026. For the [one-weight scalar decoder](dyadic_scalar_exact_adaptive_nonadaptive_probe_cost_20261210.md), permit arbitrary-degree integer-valued coefficient probes \(P\) whose denominators have 2-adic valuation at most \(t\). For \(Q=2^J,\ J\ge t+4\), at least \(Q/2^{t+4}\) predetermined probes are necessary. At \(t=1\) this is **exactly \(Q/32\) for \(J\ge7\)** using half-integral quartics. This is half the optimal cost at degree two, even with the same allowed denominator.

## Lower bound for all degrees

Write \(F=DP\in\mathbb Z[w]\), \(v_2(D)=t\). For antipodes \(x,x'\) the lift difference is \(\pm Q/2\). The first-order Taylor expansion for \(F\), divided by \(D\), has remainder zero mod \(Q\). Separation requires \(\ell=v_2(F'(x))\le t\), giving a change in the probe argument of valuation \(J-1-t+\ell\). If \(v_2(P(x))\le J-4-t+\ell\), the stripped odd unit does not change mod 8, which leaves its scalar Fourier coefficient unchanged. Thus separation requires \(v_2(F(x))\ge J-3+\ell\).

Partition the interval by residues modulo \(2^{t+1}\). A class with a potentially separating endpoint has constant \(\ell\le t\); for \(x\ne y\) in that class, Taylor gives \(v_2(F(x)-F(y))=\ell+v_2(x-y)\). It follows that every potentially separating endpoint in this class lies in a single class modulo \(2^{J-3}\). This holds for both ends of each separated pair, and both belong to the same coarse class. Thus the class contributes at most four antipodal pairs. There are \(2^{t+1}\) coarse classes and \(Q/2\) pairs to separate, giving the bound.

## A predetermined half-integral quartet construction

Let \(R=Q/8\), \(H(z)=z(z-1)(z-2)(z-3)/2\), and use \(P_u(w)=H(w-u)\) for \(u=0,4,\ldots,R-4\). With \(r=z\bmod4\) in \(\{0,1,2,3\}\), the factors other than \(z-r\) contribute exactly one power of two. Hence \(v_2(H(z))=v_2(z-r)\). Exactly one probe has conductor at most eight; it identifies the root block and \(H(w-u)/R\bmod8\). This leaves exactly one lift in each of four consecutive root classes: \(H'(r)=-3,1,-1,3\) are odd, and expansion of \(2H\) at two congruent lifts shows the difference quotient for \(H\) is odd.

Use another index \(v=u+\Delta\) with \(\Delta=\pm R/4\) chosen to stay in the list. Because \(J\ge7\), \(\Delta\) is divisible by four. The expansion on the four candidates gives
\[
 \frac{H(w-v)}{\Delta}\equiv
 \frac{H(w-u)}{\Delta}-H'(r)+11\Delta/2\pmod8 .
\]
In fact the quadratic coefficient of \(H\) at \(z=w-u\) is \((6z(z-3)+11)/2\); \(z(z-3)\) is even and \(\Delta/2\) is even, so the variable part contributes zero mod 8 here. The cubic and quartic terms vanish after division by \(\Delta\). Also \(H'(z)\equiv H'(r)\bmod8\) since \(z-r\) is a multiple of \(R\) and \(H'\) has integer coefficients. The first term on the right is a common multiple of four mod 8. Thus the four resulting units are odd and distinct mod 8. The companion probe has conductor 32, where four odd phases are distinct. Finite phase replay separates all sites at \(Q=128,256,512,1024,2048,4096\).

## Higher block construction

For \(m=2^k\le R\), use \(H_m(z)=m\binom zm\). Its coefficient denominator has valuation at most \(m-1-k\). The same root-block proof works: on \(z\equiv r\bmod m\), the factors other than \(z-r\) contribute exactly \(v_2((m-1)!)\) powers of two. After dividing their product by \((m-1)!\), the resulting odd factor changes by a multiple of \(2^{J-3-(k-1)}\) between lifts in one root class mod \(R\) (normalize each factor before subtracting products). Consequently the difference of the \(H_m\) values has the exact valuation of the lift difference. Use \(Q/(8m)\) translated probes to identify the unique block and the lift within each possible root class. Predetermined affine probes on the low \(k\) bits select the true root class, using at most \(\max(1,m/8)\) additional queries. This gives a uniform upper bound \(Q/(8m)+\max(1,m/8)\) whenever \(t\ge m-1-k\); sharpness is not asserted for the larger caps.
