# Two grade-two inverse-totient rays: a prime flag and a distinct-sum obstruction

**Proved.** For \(a\ge1\), let \(I(q)\) be one if \(q\) is prime and zero otherwise. The two exact fiber counts are
\[
\begin{split}
 |\varphi^{-1}(12\cdot13^a)|&=2+3I(6\cdot13^a+1)+2I(12\cdot13^a+1),\\
 |\varphi^{-1}(4\cdot5^a)|&=2+3I(2\cdot5^a+1)+2I(4\cdot5^a+1)\\
 &\quad+2\#\{1\le i<a-i:~2\cdot5^i+1,\,2\cdot5^{a-i}+1\text{ both prime}\}.
\end{split}
\]
Thus the grade-two move from 13 to 5 changes the transient branch from two single prime flags to a genuine distinct additive sum. On the 13-ray there are arbitrarily long consecutive intervals of exact multiplicity two, and near any large exponent bound \(X\) such an interval in \([X/2,X]\) has length at least
\[
                       (\sqrt{90/(49\log13)}-o(1))\sqrt{\log X}.
\]
These statements continue the [persistent-vs-transient prime-power ledger](cauchy_carmichael_prime_power_persistent_frontier_20261211.md). Neither ray can contain a singleton, and no prime infinitude is needed.

## 1. List the complete possibilities, including the 2-part

Fix \(p=5\) or \(13\), \(m=(p-1)p^a\), \(a\ge1\). Any preimage retaining \(p\) spends the whole two-adic budget of two on \(p-1\); it has exactly one odd prime factor and is \(p^{a+1}\) or \(2p^{a+1}\). With \(p\) omitted, an exterior odd prime has exponent one because \(\varphi(q^e)\) would otherwise contribute \(q\) to \(m\). The only possible nonexterior odd prime aside from \(p\) is 3 on the 13-ray. A single weight-two exterior prime must be \(m+1\) and contributes itself and twice itself. A single exterior prime of weight one can use the other two-adic digit either by adjoining \(2^2\) to the preimage or by adjoining a second odd prime of weight one. Keeping track of this \(2^2\) option is essential; merely counting unordered odd supports gives the wrong coefficient.

For \(p=13\), a weight-one predecessor with odd cofactor 1 has form \(2\cdot13^j\). Its successor is composite for \(j\ge1\), because \(13\equiv1\bmod3\); its sole candidate is \(q=3\) at \(j=0\). If two weight-one primes are used with \(p\) omitted, at least one must have that cofactor 1, so it is 3. Its exponent cannot be two, since that would consume the factor 3 of \(m\) and leave the same impossible exterior cofactor 1. Accordingly the only weight-one exterior prime that survives is \(z=6\cdot13^a+1\), and its three preimages are \(3z,4z,6z\).

For \(p=5\), all weight-one primes have form \(2\cdot5^j+1\), with \(j=0\) giving 3. The singleton \(z=2\cdot5^a+1\) times 4 and the pair with 3 again give \(3z,4z,6z\). Two distinct positive indices must sum to \(a\); each admissible unordered pair furnishes two preimages. Positive even \(j\) never gives a prime, by reduction modulo 3, so the pair term vanishes for odd \(a\). On that odd subsequence \(4\cdot5^a+1\) is also composite by the same prime. In particular \(a\equiv5\bmod6\) implies multiplicity two since 7 then divides \(2\cdot5^a+1\). The distinction at even depths is a real equality-slice obstacle, not a Pareto pruning problem.

The [exact divisor recursion](../../04-computation/experiments/carmichael_grade_two_prime_rays_20261211.js) compares complete integer lists at depths 1 through 8 on both rays. For example at \(a=1\) the 13-ray has seven preimages, while at \(a=3\) it has five.

## 2. Simultaneously suppress the two flags on the 13-ray

Every even \(a>0\) makes \(6\cdot13^a+1\) composite by 7. The following small prime divisors screen the weight-two flag \(12\cdot13^a+1\) on fixed residue classes:
\[
 (a\bmod4,a\bmod10,a\bmod18,a\bmod30,a\bmod36)
                 =(3,5,6,16,22)\quad\text{respectively},
\]
using the primes \(5,11,19,31,37\), respectively. Each congruence is used on its own, not all at once. Their union screens 74 of the 180 exponents per period, including 20 even ones, as can be checked by elementary CRT or the replay. In particular an explicit union of arithmetic classes of density \(1/9\) has exact multiplicity two at all positive depths.

Now fix a proposed interval length \(L\). For offsets \(1\le i\le L\), only unscreened flags need attention. Pick a prime divisor \(\ell\) of each such \(6\cdot13^i+1\) or \(12\cdot13^i+1\), respectively, and take \(M\) to be the lcm of 180 and the periods \(\ell-1\). Each \(\ell\) differs from 13; at all offsets \(i+tM\), the same divisibility holds, and \(t\ge1\) makes every candidate larger than the chosen divisor. The periodic screens remain valid. The new periods satisfy \(\ell-1<13^{i+1}\); the two unscreened densities are respectively \(1/2\) and \(53/90\). The sum of \(i+1\) over their periodic sets up to \(L\) is therefore at most \((49/90)L^2+O(L)\). Hence
\[
                          \log M\le (49\log13/90)L^2+O(L).
\]
Taking \(L\) below the displayed asymptotic threshold makes \(M=o(X)\), and the largest \(t\) with \(tM+L\le X\) puts the translated interval in \([X/2,X]\). Here \(X\) measures **exponent depth**, not the size of the totient value. On the 5-ray this method screens individual flags but does not automatically screen the even additive sum term.
