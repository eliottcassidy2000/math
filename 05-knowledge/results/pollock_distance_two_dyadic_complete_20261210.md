# Exact dyadic distance-two overlap closes the first three-shell Pollock sieve

**Proved.** The joint local density of the two balanced moment labels \((A,B),(A+2,B-2M)\) has an explicit dyadic factor of period 16. The previously [unevaluated distance-two term](pollock_three_shell_correction_20261210.md) in the three-shell window is now fully explicit. In particular \(\rho_{02}(M)-\rho_{012}(M)\) is periodic modulo 11088, with minimum about \(0.000862660265\) at \(M\equiv74\) and maximum about \(0.001516245808\) at \(M\equiv609\) (these residues are witnesses, not uniqueness assertions). This is still a local/real sieve, not an integer representability test.

| \(M\) | dyadic distance-two factor |
|---|---:|
| \(0\bmod4\) | \(377/15872\) |
| \(2\bmod4\) | \(359/15872\) |
| \(\pm1\bmod16\) | \(43105/1523712\) |
| \(\pm3\bmod16\) | \(14327/507904\) |
| \(\pm5\bmod16\) | \(129005/4571136\) |
| \(\pm7\bmod16\) | \(43051/1523712\) |

## 1. Separate the orientation of the all-even descent

Write \(\mu=46/93\) for the single-label Haar density at 2 and \(\nu_j\) for its part on the quadratic residue class \(j\bmod4\). The [exact dyadic chart](pollock_joint_moment_dyadic_complete_20261210.md) gives
\[
        \nu_1=\nu_3=1/8,\qquad \nu_0=1/8+\mu/32,\qquad
        \nu_2=\mu-1/4-\nu_0 .
\]
Two odd quadratic labels at distance two cannot coexist: their required cubic parities differ, while subtracting \(2M\) preserves cubic parity. For two even labels, the one of quadratic valuation one forces the other (quadratic coordinate divisible by four) into the all-even descent. Thus we have an orientation with first pair \((4a,8b)\), and one with last pair \((4a,8b)\). Each contributes \(1/32\) times a density over the single-label domain of \((a,b)\).

For even \(M\) both orientations were evaluated in the three-shell note, giving the displayed even rows. For odd \(M\) the orientation with last pair \((4a,8b)\) is the only one passing the middle odd label, hence contributes exactly the known triple dyadic factor \((\mu-1/24)/32=337/23808\). It remains to compute the **first-descent** orientation, with other pair \((4a+2,8b-2M)\).

## 2. First descent: odd \(a\) and \(a\) divisible by four

For odd \(a\), the later label is in the regular class \(A\equiv6\bmod8,\ B\equiv2\bmod4\), so all this mass \(1/4\) passes.

For even \(a\), the later label is singular: solve
\[
       (2a+1)u-10u^3=4b-M,\qquad S=(2a+1-5u^2)/4
\]
over \(\mathbf Z_2\); it passes precisely when \(S\) is a three-square value. When \(a=4v\) and \(b\) is odd, the original chart is unrestricted on these parities, of mass \(1/8\). At fixed \(b\), \(S\) is uniform over the odd coset as \(v\) varies. Indeed a variation \(\Delta v\) changes \(u\) by a multiple of \(8\Delta v\) using the isometric root equation, so \(\Delta S/(2\Delta v)\) is odd. The resulting isometry onto the odd coset is onto at each finite depth. Only one odd residue mod 8 is forbidden. This case contributes \(3/32\).

For \(a=4v\) and \(b\) even, the starting label itself descends: \(b=8b'\) with \((v,b')\) locally admissible. Modulo 16 the new root obeys \(u\equiv-7M\) for \(v\) even, and \(u\equiv M\) for \(v\) odd (the coefficient of the cubic congruence is \(8v-9\)). Thus the new odd \(S\) fails its mod-8 test at exactly one \(v\) class \(j\bmod4\): \(j=2,1,3,0\) for \(M\equiv\pm1,\pm3,\pm5,\pm7\bmod16\), respectively. This contributes \((\mu-\nu_j)/32\) *inside* the first-descent factor.

## 3. The double three-square case at \(a\equiv2\bmod4\)

Write \(a=4c+2\). The starting admissible cases partition into:
- regular \(b\equiv2c\bmod4\), mass \(1/32\) for each of the two parities of \(c\);
- \(c\) odd and the extra singular \(b\equiv2(c+1)\bmod8\), mass \(1/64\);
- \(c\) even and \(b\equiv2\bmod4\), with a three-square test on a uniform normalized variable, sector mass \(1/32\) **before** that test.

The new \(u\) satisfies \(u\equiv-3M\bmod8\) since \(b\) is even. Hence \((5u^2-1)/4\equiv3\bmod4\) for \(M\equiv\pm1\bmod8\) and \(1\bmod4\) for \(M\equiv\pm3\bmod8\). The new \(S\) is then \(2\bmod4\), automatically allowed, on \(a\equiv2\bmod8\) in the first case and on \(a\equiv6\bmod8\) in the second. On the other \(a\) class, \(S/4\) is Haar at fixed \(b\) as \(a\) varies over its mod-8 class by the same isometry argument (the leading change is \(\Delta a/8\)). In the extra singular \(a\equiv6\) sector this requires splitting \(a\) mod 16 to make \(b\)'s class fixed: the two equal-size sectors give opposite \(S/4\) parities, because the new \(u\bmod16\) depends only on \(a\bmod8\) and \(b\bmod4=0\). Thus they together give Haar as well.

Only when \(M\equiv\pm3\bmod8\) are **both** tests singular on the third starting sector. Write \(a=8v+2,\ b=4w+2\), let \(\xi\) be the original root, and put \(s=(4v+1-5\xi^2)/4\), the old three-square variable. The root isometry and the affine \(v\)-change make \((s,\xi)\) independent uniform on \(\mathbf Z_2\) times the odd coset. In the new chart put \(T=S/4\). Then
\[
 v=s+(5\xi^2-1)/4,\quad
 2a+1=16v+5,\quad 4b-M=8(4s\xi-5\xi^3)-M,\quad
 T=v-5(u^2-1)/16 .
\]
For fixed \(s\) and \(\xi\bmod4\), a change in \(\xi\) of valuation \(k\ge2\) changes \(v\) with valuation \(k-1\), and changes both new root inputs by multiples of \(2^{k+3}\). Consequently \(\Delta u\) is divisible by \(2^{k+3}\) and the correction \(\Delta(u^2)/16\) has valuation at least \(k\). So \(T\) is uniform on a parity coset. Its parity is fixed by \(v\equiv s+1\bmod2\) and \(u\equiv3(8-M)\bmod16\). It agrees with \(s\) if \(M\equiv5,11\bmod16\) and is opposite if \(M\equiv3,13\bmod16\).

A Haar three-square test accepts \(3/4\) of odd values and \(11/12\) of even values, by removing the \(4^j(8b+7)\) classes. Hence in the double singular sector both tests pass with probability \(101/144\) for matching parities and \(11/16\) for opposite parities. This is the correlation lost by multiplying two single-chart densities.

Summing the three cases at \(a\equiv2\bmod4\), their contribution is \(37/384\) for \(M\equiv\pm1\bmod8\), and \(7/96+\theta/32\) for \(M\equiv\pm3\bmod8\), where \(\theta\) is the corresponding double-singular success probability. Add \(1/4+3/32+(\mu-\nu_j)/32\), multiply by \(1/32\) for the first descent, and add \(337/23808\) for the last descent. This gives the odd rows in the table.

## 4. The fully explicit next-window coefficient

At every odd bad prime use the same primitive predicates and recursion as in the [adjacent-shell sieve](cauchy_pollock_adjacent_shell_overlap_20261210.md), but test offsets \(0,2\). At most one descended origin is possible since the quadratic labels differ by two, a unit there. The resulting factor is \(c/q^2+e\mu_p/p^5\), where \(c\) is the number matching both primitive predicates and \(e\) counts possible distinguished descended origins. Its varying odd factors have periods among \(9,7,11\); at 5 and 13 the two excluded quadratic positions are disjoint and give constant factors, and the large bad primes have only the origin tests. The [replay](../../04-computation/experiments/pollock_distance_two_dyadic_20261210.js) brackets each dyadic residue using finite lower and upper charts (leaving unresolved three-square tails undecided), and compares exact rational products over period \(16\cdot9\cdot7\cdot11=11088\). Thus the coefficient of \(J_2\) in the three-shell formula is now a completely explicit rational function of the total's residue. No integer height conclusion follows.
