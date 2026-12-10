# Full factorial port divisibility rules out a transitive apex deletion

December 10, 2026. This complements the [regular-core obstruction](gauss_strong_factorial_port_divisor_regular_core_obstruction_20261210.md) at the opposite end of the score spectrum. Write \(q=p^a\) for an odd prime power. If deleting one vertex of \(T\) leaves a transitive tournament, then:

* At orders \(q\) and \(q+1\), full exponent \(v_p(n!)\) in \(\gcd_k P_k(T)\) is impossible for \(q\ge5\). At \(q=3\) the witnesses are the triangle and, at order four, the triangle with an ordered singleton; in particular the latter is not strong.
* At order \(2q\), full exponent is impossible for **every** odd prime power \(q\ge3\).

Thus the known strong six-, eight- and ten-vertex successes in the two-orbit problem require deleting at least two vertices to become transitive. These assertions concern the whole ordered cover sequence \(P_k\).

## Read the longest odd cycle from the two endpoint gaps

Order the transitive core as \(1,\ldots,m\), with the apex outside. Let \(a_i=1\) if the apex beats \(i\), and zero otherwise. Every directed cycle contains the apex, so no nonempty cycle packing contains two cycles. For an odd length \(\ell\) the count is therefore exactly
\[
 C_\ell=\sum_{i<j}a_i(1-a_j)\binom{j-i-1}{\ell-3}.
\]
Start the cycle at the apex; the remaining vertices must appear in increasing order and have these endpoints. The cover polynomial is \(k^{m+1}+2\sum_{\ell\ {\rm odd}\ge3}C_\ell k^{m+2-\ell}\).

Use the [prime-power central-factorial fingerprints](https://app.slack.com/archives/C0CR5PHT4LR/p1796947012326159) and their [even counterparts](https://app.slack.com/archives/C0CR5PHT4LR/p1796947028772169). At \(n=q\) the coefficient of \(k\) is forced to be \(-1\bmod q\). But a spanning cycle is possible at most once, so the coefficient is zero or two. This excludes every \(q\ge5\); the triangle at \(q=3\) works.

For \(n=m+1\) even, the largest odd length is \(m\). If \((a_1,a_m)\ne(1,0)\), there is no full-span endpoint pair and at most one of the two pairs at distance \(m-2\), so \(C_m\in\{0,1\}\). If \((a_1,a_m)=(1,0)\) and \(m\ge5\), then
\[
 C_m=m-2+z,\qquad z=(1-a_{m-1})+a_2\in\{0,1,2\}.
\]
For \(n=q+1\) or \(2q\), the possible residues of \(2C_m\) modulo \(q\) are consequently \(0,2,-4,-2\). The required \(k^2\) coefficient is \(-1\) at \(q+1\) and \(+1\) at \(2q\). This finishes the former for \(q\ge5\) and the latter for \(q\ge7\). At \(q=3,n=4\), direct length-three counting yields a blind board only when \(C_3=1\), that is, exactly a triangle plus an ordered singleton.

## The two surviving congruence checks at \(2q\)

At \(q=3,n=6\), the longest-cycle congruence requires both endpoints to be active and \(z=1\). Thus \(a_2=a_4\), and \(C_5=4\). There are four interior choices, and the number of triangles is either 4 or 5. The mod-3 coefficient of \(k^4\) in \((k^3-k)^2\) requires \(C_3=5\). But then \(P_1=1+2(5+4)=19\), not even divisible by 3. This rules out full exponent two.

At \(q=5,n=10\), the longest-cycle congruence forces both endpoints and \(z=0\), so \(a_1=a_8=1\), \(a_2=a_9=0\). Write \(h_d=\sum_{j-i=d}a_i(1-a_j)\). In the mod-5 coefficient test, \(C_7\equiv h_5\bmod5\); the binomial weights at gaps 6 and 8 vanish and there is no gap-7 pair. Therefore \(h_5=0\), which forces \(a_4=0,a_6=1\). Only the three bits \(a_3,a_5,a_7\) remain. In increasing little-endian order on these three bits the ordered pairs \((C_3,C_5)\bmod5\) are
\[
 (4,1),(2,4),(0,1),(2,4),(3,1),(0,1),(3,1),(4,1).
\]
For example compute \(C_3=\sum h_d\) and \(C_5\equiv h_3+3h_4+1\bmod5\). None equals \((0,4)\), which is required by \((k^5-k)^2\). This excludes the model even before the mod-25 condition. The two finite checks also agree with direct enumeration of all apex bitwords at orders six and ten.
