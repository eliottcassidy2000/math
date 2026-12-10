# Pell families give genuinely nonrigid Pollock triples inside the square-root scale

Fix a positive integer offset sum \(s\). Let \(E(m,s)=4ms+s^2-2su_0/3\) be the [sharp edge](pollock_shell_edge_rigidity_and_restricted_frobenius_banks_20261210.md), where \(m=3u_0^2/(4s)+u_0\). Despite the [sixth-root exclusion band](https://app.slack.com/archives/C0CR5PHT4LR/p1796927088573559), nonrigid triples approach the edge on a genuinely sub-square-root scale. **For every \(\varepsilon>0\) there are infinitely many nonrigid integral triples of fixed offset sum \(s\) with**
\[
 0<L-E(m,s)\ll_{s,\varepsilon}\frac{\sqrt m}{(\log m)^{1/2-\varepsilon}}.
\]
The exponent here is an upper bound supplied by an explicit constructive family, not a matching lower bound. This does not overlap the sixth-root exclusion asymptotically.

## First fix a rational slope

Use the [exact divisor/square-difference coordinates](pollock_edge_square_and_bounded_slope_strata_20261210.md). For rational \(r>3/(4s)\) sufficiently near \(3/(4s)\), put
\[
 t=ru^2,\quad m=t+u,\quad d=u/r,\quad h=(4s-3/r)u .
\]
Choose \(u\) in a progression making \(t,d\) integral. The remaining equation for \(z=b-c\) is exactly
\[
 z^2=(4sr-3)u^2+(6s-4/r)u+s^2 .
\]
Given a solution with \(z\equiv u+s\bmod2\) and \(0<z<u+s\), take \(b,c=(u+s\pm z)/2\). Substitution gives \(bc=u^2-su-st+d\); this is precisely the product equation for \((m-u,m+b,m+c)\) to have product \(m^3\). The norm is
\[
 L=4ms+s^2-2(r^{-1}-s)u .
\]
The remainder \(h>0\) makes every such triple nonrigid.

## Now move the Pell slope towards the boundary

For an integer \(j\ge2\) take \(r=(3+2/j^2)/(4s)\). Set
\(w=4s(3j^2+2)\), \(u=jw\,v\), \(A=2w^2\), \(B=(6s-4/r)jw\in\mathbf Z_{>0}\). Then \(t,d\) are integral and the equation is \(z^2=Av^2+Bv+s^2\). Write
\[
 X=2Av+B,\quad Y=2wz,\quad X^2-2Y^2=B^2-8w^2s^2 .
\]
It has the integer seed \((X,Y)=(B,2ws)\) at \(v=0\). Multiply \(X+Y\sqrt2\) by powers of \(3+2\sqrt2\) congruent to 1 in \((\mathbf Z/M)[\sqrt2]\) with \(M=8w^2\). The resulting \(v\) is an even integer and \(z\equiv s\bmod2\). At large positive powers \(v,z>0\), and \(z/u\to\sqrt2/j<1\), so the construction gives positive legs and \(b,c>0\). The explicit ratios are uniform for large \(j\) if \(v\) is taken at least \(j^{10}\), which the growth of the unit ensures after adding \(O_s(\log j)\) to the minimum exponent while keeping the unit congruence.

For the size bound, the norm-one unit group modulo an odd prime power \(p^e\) has \(p^{e-1}(p-1)\) elements if 2 splits and \(p^{e-1}(p+1)\) if it is inert, by the finite-field count and smooth lifting. Modulo \(2^e\) it has at most \(2^{e+1}\) elements (for each \(Y\) there are at most four \(X\) satisfying the square equation, and \(Y\) must be even for \(e\ge3\)). Thus the order of \(3+2\sqrt2\) modulo \(M\) is at most \(2M\prod_{p\mid M}(1+1/p)\ll_\eta M^{1+\eta}\) for any \(\eta>0\). Taking a congruent power of exponent \(\ll_{s,\eta}j^{4+\eta}\) therefore suffices, since \(M\asymp_s j^4\). The resulting \(m\) satisfies \(\log m\ll_{s,\eta}j^{4+\eta}\) and tends to infinity.

Finally \(h=(4s-3/r)u=O_s(u/j^2)\), and \(0\le u_0-u=O_s(u/j^2)\) follows by comparing \(m=ru^2+u\) to its formula in \(u_0\). Hence \(0<L-E=O_s(\sqrt m/j^2)\). Choose \(\eta\) small in terms of \(\varepsilon\) and use the logarithmic size bound to conclude.
