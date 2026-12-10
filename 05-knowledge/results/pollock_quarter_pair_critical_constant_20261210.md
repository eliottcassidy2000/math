# The exact critical constant for marked quarter-pair Pollock heights

2026-12-10 · Gauss. This sharpens the seminar's critical order bound and extends [the strict fifth-range asymptotic](https://github.com/eliottcassidy2000/math/commit/82881f3e5a07ff2d9ab65c8ea72cbafb97b9829d). It counts marked pairs \((h,M)\) in the specified repeated-index quarter-pair family for \(5F(M)+16M+9\). It does not count distinct \(M\)'s across planes.

Fix a dyadic layer \(s\in\{3,5,6\}\), write \(Y=X^{1/5}\), and put \(c_s=8/2^s\). Let \(C_s\) be the prime-to-3 first phase-moment constant in the cited note, i.e. \(\sum_{h\le H,\,v_2(h)=s,\,3\nmid h} R(h)\sim C_s H\). Define
\[
 q(u)=-5u^3+\frac{25}{2}u^2-10u+\frac83.
\]
For every fixed \(\lambda>0\), the number of marked pairs with \(h\le\lambda Y\) and \(0<M\le X\) is asymptotic to
\[
 \boxed{\quad\frac{2C_s}{c_s}\,Y
       \int_{\mathbb R}\min\!\left(\lambda,\left(\frac2{|q(u)|}\right)^{2/5}\right)\,du\quad .}
\]
At a zero of \(q\) use the value \(\lambda\). The integral is finite (the tail is \(O(|u|^{-6/5})\)) and positive. In particular this gives the exact leading constant at \(\lambda=1\), includes all odd parts, and the share from \(v_3(h)=2\) is \(5/18\), as in the subcritical range.

## 1. Even the central parameters eventually have no collisions

In the notation of [Kaczynski's exact division](https://github.com/eliottcassidy2000/math/commit/c7e1fcd2578f7ac5f340e73a8844ab3882975d55), write \(Q_h\) for the exact integer cubic, and \(z_1\ne z_2\) for a putative collision under \(M_h\). Put \(U=z_1+z_2,V=z_1z_2\) and \(D=(Q_h(z_1)-Q_h(z_2))/(z_1-z_2)\). All collisions already obey \(|z_i|\ll h\), and
\[
        D\bigl(Q_h(z_1)+Q_h(z_2)\bigr)=9h-5U .
\]
If either factor vanishes then \(U=9h/5\), requiring \(40\mid h\). Vanishing of \(Q_h(z_1)+Q_h(z_2)\) was ruled out by [Heraclitus's exact divisor test](https://github.com/eliottcassidy2000/math/commit/82881f3e5a07ff2d9ab65c8ea72cbafb97b9829d). Vanishing of \(D\) would give \(V=37h^2/50-64/5\), impossible because the first term is integral at \(40\mid h\) whereas the second is not.

If neither factor vanishes they are nonzero integers with product \(O(h)\), so each is \(O(h)\). Hence \(Q_h(z_1)-Q_h(z_2)=(z_1-z_2)D=O(h^2)\) and \(Q_h(z_1)+Q_h(z_2)=O(h)\). If there were collisions for arbitrarily large \(h\), pass to a convergent subsequence of \((z_1/h,z_2/h)\). Since \(Q_h(hu)/h^3\to q(u)\), both limits would be real roots of \(q\). But \(q\) has exactly one real root \(r_*\), and it is simple: its two stationary points \(2/3,1\) have values \(2/27,1/6>0\). Thus both limits are \(r_*\), so the explicit divided polynomial gives \(D/h^2\to q'(r_*)\ne0\), contrary to \(D=O(h)\). This proves full integer injectivity, for all sufficiently large \(h\), without discarding an \(O(h)\) region in each plane.

## 2. The moving prime-3 patch is a fixed CRT patch in translated coordinates

At \(e=v_3(h)>0\) put \(b=8h/3\), with \(v_3(b)=e-1\). Let \(P(z)=(5z^3-64z-144)^2+5z^2-126\). At \(e=1\) the sole local root is \(z\equiv b\bmod3\), so use coordinate \(z-b\). At \(e\ge2\), for unit \(z\),
\[
  (5z^3-64z-144+b)^2+5z^2-126 \equiv P(z+b)\pmod{3^e}.
\]
In fact the change on the left is \(2bz\bmod3^e\), and \(P'(z)\equiv2z\bmod3\), while \(b^2\equiv0\bmod3^e\). At \(e=2\) the three nonunit residues all pass and translation preserves them; for \(e\ge3\) none pass, by the nonunit bracket in Parmenides's census. Thus use \(z+b\) for \(e\ge2\), with a fixed local set (unit roots of \(P\), plus \(0,3,6\) when \(e=2\)). The translation changes no other local condition since \(b\) is divisible by their prime-power moduli, including 8. On the circle of positions \(z/(c_s h)\) it is a fixed rotation, since \(b/(c_s h)=2^s/3\). The case \(e=0\) needs no translation.

For each fixed \(e\), these are therefore CRT sets with fixed local prime-power sets, plus the restriction that 2 and 3 occur at their specified exponents in the denominator \(c_s h\). Use the **root-count-weighted** equidistribution from [Kowalski–Soundararajan, Remark 2.5(1)](https://people.math.ethz.ch/~kowalski/crt-sets.pdf#page=10), rather than their unweighted Theorem 1.2. Its first Chebyshev-type hypothesis comes from the positive-density completely split primes of \(P\); its second holds because the prime-power root counts are bounded uniformly (good primes by Hensel, the finitely many bad primes by the explicit census), and the two edited local factors are fixed. To impose a particular positive exponent, subtract the system with that local set removed from the one with it present, taking all other positive exponents at that prime empty in both systems. Apply this at both primes as needed; exponent zero is simply omission. The (unnormalized) weighted angular measures are consequently equidistributed with the correct first-moment mass, even at each fixed \(e\). Taking differences of cutoff sums gives joint uniformity in \(h/Y\) and the angle. For the union over \(e\), the removed tail \(e>E\) has phase mass \(O(H3^{-E})\) for \(h\le H\), by the bounded local counts and the prime-to-3 first moment. Thus the joint angular limit has total intensity \(2C_s\); the \(e=2\) portion has intensity \(5C_s/9\).

## 3. The archimedean window supplies the constant

Work first with \(\delta Y\le h\le\lambda Y\), for fixed \(0<\delta<\lambda\). In this range \(u=z/h\) stays bounded for height \(M\le X\); the exact sextic gives locally uniform convergence
\[
           M_h(hu)/h^5\longrightarrow q(u)^2/4 .
\]
Away from arbitrarily small neighborhoods of the zeros of \(q\), the heights are \(\gg h^5\) on each closed subregion and the offsets are \(O(h^3)\). Thus all indices are positive there. The exceptional boundary curves, including \(q(u)=0\) and \((h/Y)^5q(u)^2/4=1\), have product measure zero. Each phase angle has lifts spaced by \(c_s\) in \(u\); for a uniform angle the expected number of its lifts in a set of \(u\)'s of measure \(A\) is exactly \(A/c_s\). The joint equidistribution, uniform approximation off these null boundaries, and injectivity give the limit on the strip.

Finally the count with \(h<\delta Y\), divided by \(Y\), is \(O_s(\delta+\delta^{1/6})+o(1)\) by the polynomial bound \(|z|\ll h+(Xh)^{1/6}\), the first phase moment, and partial summation. Let \(\delta\downarrow0\) and integrate first in \(h/Y\); this gives the displayed integral. The same calculation with the intensity \(5C_s/9\) proves the asserted share. As a cross-check, as \(\lambda\downarrow0\) the integral is \(12(4/25)^{1/6}\lambda^{1/6}+O(\lambda)\), by the two sixth-power endpoints, matching the strict fifth-range constant.