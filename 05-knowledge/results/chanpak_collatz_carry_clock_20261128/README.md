# Collatz clocks for the one-color Farey loss

2026-11-28. The [one-color loss](../chanpak_absolute_cycle_packing_zeta_20261128) is \(3m+1\), where \(m=a+b\) is the sum of the half-addresses and the two-color gain is always 2. Its consecutive-odd Collatz run is **the same clock** that controls large carries in the count decoder. We can now specify both that run and its first division by more than 2, in all but \(O(4^e H^{3/4})\) odd critical shells, where \(e\ge2\) is the specified exit valuation. In particular, for fixed \(\delta>0\), for density-one odd parents in \([H,2H]\) every exit valuation \(2\le e\le(1/8-\delta)\log_2 H\) can be realized (when that interval is nonempty).

## 1. An exact common clock

Use the [shortcut Collatz map](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13), \(T(m)=(3m+1)/2\) for odd \(m\), \(T(m)=m/2\) otherwise. On an odd sum line put \(m+1=2^d k\), \(k\) odd. For \(0\le j<d\),
\[
m_j=T^j(m)=2^{d-j}3^j k-1.
\]
The first \(d-1\) odd-to-odd transitions use exactly one division by 2 each. At \(m_{d-1}\equiv1\bmod4\), the next odd-to-odd accelerated step uses exactly
\[
e=v_2(3m_{d-1}+1)=1+v_2(3^dk-1)\ge2.
\]
Thus a complementary suffix of \(d\) bits is not just an analogy for a long rising branch. Its **exact** depth is the number of initial ones in the shortcut parity vector; the one-color loss is the numerator of the first odd step. In particular the raw loss has valuation 1 when \(d\ge2\); it is \(\text{loss}+2=3(m+1)\) that detects arbitrary depth. Two equal two-color edges can hide different clocks even **inside** the odd-run chart: the physical flank pairs \((x,y)=(8,406),(4,762)\) both give \(1113467\to1113469\), but have hidden sums \(m=207,383\) and clocks \((d,e)=(4,3),(7,6)\).

## 2. Read the carries with two moving addresses

On an odd line the exact lower count is
\[
L(a,b)=140+1280ab+287a+353b+29(f(a)+f(b)),
\qquad f(2u+t)=f(u)+(1-t)(u+[u\ {\rm odd}]).
\]
For \(n=2^\nu r>0\), \(r\) odd, telescope the recurrence to get
\[
f(n)-f(n-1)=n-\tfrac{3r-1}{2}+[\nu>0]-[r\equiv3\bmod4].
\]
Indeed the first odd increment at \(r=2u+1\) is \(-u-[u\text{ odd}]\); at every doubling of an increment the extra summand is half the new input plus a parity term that occurs only at the first doubling.

A step along the sum line is \((n-1,v)\to(n,v-1)\), where \(n+v=m+1\). Write \(r_n,r_v\) for their odd parts and \(E=[r_v\equiv3]-[r_n\equiv3]\) modulo-4 indicators. Then the exact jump is
\[
J(n,v)=1251(v-n)-66+\frac{87}{2}(r_v-r_n)+29E.
\]
The evenness indicators cancel because \(n,v\) have the same parity. If \(2^d\nmid n\), their valuations coincide, at a value below \(d\); the jump is a linear slope in \(v-n\), up to an error of at most \(29\). If \(2^d\mid n\), then \(2^d\mid v\), their valuations are unequal and exactly one is \(d\). So the only large jumps near balance can lie at multiples of \(2^d\), with alternating roles: a positive big jump is on the \(n\equiv0\bmod2^{d+1}\) half, and a negative one is on the other half, **provided** \(n,v\asymp\sqrt X\) and the scan stays sufficiently close to balance that \(|v-n|\ll \sqrt X/2^d\) with a small enough constant. In this range the smaller-valuation odd part exceeds the other by \(\gg\sqrt X/2^d\). The decoder below can meet that small-constant condition. This says which of the sparse carries can actually skip a target in an upward search.

The dynamics split cleanly at a carry. On \(2^d\mid n,v\) apply \((n,v)\mapsto(3n/2,3v/2)\): the sum line moves exactly to \(T(m)\). For \(0\le j<d\) both transported addresses are even, so their odd parts scale by \(3^j\) and their mod-4 indicators swap at each step. Hence
\[
J_j=1251(3/2)^j(v-n)-66+\frac{87}{2}3^j(r_v-r_n)+29(-1)^jE .
\]
The three modes \(3/2,3,-1\) separate the archimedean imbalance, odd-part carry and mod-4 correction. Three readings \(J_0,J_1,J_2\) recover the three components by Vandermonde inversion when \(d\ge3\). This is an exact two-address transport, not a claim that the tournament counts themselves iterate under Collatz. It complements the repository's [balanced Collatz/Farey work](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80), where a single swap exposed the carry of a parity word. Here the all-odd prefix already makes the difference in scaling of the two observable modes visible.

## 3. Put a specified Collatz exit inside a power shell

Choose \(e\ge2\). The exact exit requirement is
\[
3^d k \equiv 1+2^{e-1}\pmod{2^e}.
\]
The coefficient is a unit and the right side is odd. Thus one odd class of \(k\bmod2^e\) meets the specification. For \(m=2^dk-1\) this gives a progression of sum lines of spacing \(P=2^e D\), where \(D=2^d\). The complementary bit grid itself still has spacing \(D\), and the exponent \(d\) is exact.

In each dyadic target band \(X\le N<2X\), take \(P\) the largest dyadic integer \(\le\kappa X^{1/6}\), with \(\kappa>0\) a sufficiently small absolute constant. Set \(D=P/2^e\). Use the [critical-shell argument](../chanpak_critical_shell_density_20261128) with **spacing \(P\)** for the quadratic proxy's sum lines and **spacing \(D\)** for the carry boundaries. More explicitly the first allowed peak above \(N\), advanced by one more sum line, has excess \(\Theta(\sqrt X P)\). Take a left scan of length \(W=K X^{1/4}\sqrt P\) for a sufficiently large absolute \(K\). The complementary-suffix error is \(O(\sqrt X/D+W+D)=o(\sqrt X P)\) uniformly when \(2^e=O(X^{1/12})\). Both endpoints bracket \(N\). Regular jumps are \(O(W)\), with an absolute constant, by the exact jump formula or the suffix argument. Hence outside the exceptional jump intervals there is a literal pair \(N<L<L+3\le N+C X^{1/4}\sqrt P\). The interval length is small enough for the strict \(3/2\) shell by the choice of \(\kappa\). No monotonicity of the whole scan is assumed. Since \(D\le P\), \(W/(\sqrt X/D)\le K\kappa^{3/2}\); after shrinking \(\kappa\), only the upward half of the exceptional grid contributes.

There are \(O(\sqrt X/P)\) scan lines, \(O(W/D)\) exceptional sites per line, and length \(O(\sqrt X/D)\) per jump interval. The resulting bounds are
\[
B=O\left(\frac{X^{3/4}}{D\sqrt P}\right)=O(2^e X^{1/2}),\qquad
V=O\left(\frac{X^{5/4}}{D^2\sqrt P}\right)=O(4^e X^{5/6}).
\]
For odd \(h\in[H,2H]\), use \(N=\lfloor h^{3/2}\rfloor\) in boundedly many dyadic bands \(X\asymp H^{3/2}\). Spacing \(\Omega(H^{1/2})\) of the targets gives \(O(B+V/H^{1/2})=O(4^e H^{3/4})\) failures. All constants are uniform in the range \(2^e=O(X^{1/12})\). Sum this geometric bound over \(2\le e\le E_0=\lfloor(1/8-\delta)\log_2 H\rfloor\) to get \(O(H^{1-2\delta})\) failures for **some** one of the requested exit lengths (equivalently, all other parents support every requested exit). The count chart therefore realizes a tunable first block of consecutive odd steps and a tunable exit, not just the coefficient 3 in \(3m+1\).

The specified dynamical branch is on the hidden sum \(m\), and the construction is local to a shell. Neither global Collatz convergence, an infinite nested Mills chain at \(3/2\), nor exact coverage of Chan–Pak counts follows.

## Replay

Run node replay.js. It tests the increment law, exact carry transport, and strict shell witnesses for multiple exit depths with all integer comparisons.
