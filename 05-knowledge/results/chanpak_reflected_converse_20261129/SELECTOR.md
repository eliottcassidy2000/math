# Choosing a reflected word from an even target

**PROVED, with a finite-exact base table.** For every even integer \(D\) and every \(a,b,c\ge0\), there is a reflected word with Hamiltonian heights \(N-1,N+1\) on the two sides of one physical arc flip such that
\[
                        N\equiv D\pmod{2^a3^b11^c}.
\]
The two ports are opposite on exactly one shared directed square. The word has the form \(s=u\,1^k\,v\) with \(|u|+|v|\le11\). There is an explicit digit-by-digit choice of the **single width** \(k\) for all three prime powers at once. The midpoint may be considerably larger than \(D\). Below, the same width model also gives finite searches with the actual integer size restriction.

## Choosing the width

Use the [reflected port masks and positive subset-sum identity](../pfaffian_pentagon_boundary_20261129/PORTS.md). For \(s^*\) the reversed complemented word, the two masks are \(s\,1011\,s^*\) and \(s\,1101\,s^*\). Their half-gain is the difference of two consecutive weights, identically one for every \(s\). These two differing central bits fix the gain from reversing the mutual port arc, so width selection can concern the midpoint alone.

For any fixed \(u,v\) there are six rational coefficients \(h_z\) such that at all \(k\ge1\)
\[
 N(u\,1^k\,v)=\sum_{z\in B} h_z z^k,\qquad B=(1,2,3,4,6,9).
\]
Each of the two variable blocks in the full spine is transitive with uniform external comparisons. A path visits each in at most three nonempty runs, because its two ports separate the spine vertices into three increasing sequences. An ordered allocation into \(q\) runs has \(q!{k\brace q}\) choices, in the span of \(1^k,2^k,3^k\) for \(1\le q\le3\) and \(k\ge1\). Multiplying the two block counts proves the formula, including after averaging the heights. The first six positive widths determine all coefficients by Vandermonde inversion. The coefficients of the finitely many templates used here are integers.

At a prime \(p\in\{2,3,11\}\), write \(U_p(k)=\sum_{p\nmid z} h_z z^k\). For a desired modulus \(p^n\) this equals the actual midpoint modulo \(p^n\) at any \(k\ge n\). For each template test the ten starting classes \(t\bmod10\) and keep one when the following three slopes pass. Subscripts on \(h\) are bases.

| Prime | Base value to match | Slope test |
|---:|---|---|
| 2 | \(U_2(t)\bmod32\) | \(h_3+2h_9\,3^t\equiv4\bmod8\) |
| 3 | \(U_3(t)\bmod3\) | \(h_2+2h_4\,2^t\ne0\bmod3\) |
| 11 | \(U_{11}(t)\bmod11\) | \(\sum_z h_z z^t (z^{10}-1)/11\ne0\bmod11\) |

Here is why one test at \(t\) lifts **all** higher digits. Take \(k\equiv t\bmod10\) and a positive step \(\delta\) divisible by 10. At 2 the surviving polynomial is \(h_1+h_3x+h_9x^2,\ x=3^k\). Its difference has the factor \(3^\delta-1\) of valuation \(2+v_2(\delta)\) and a factor with valuation two by the slope test, since \(3^{k+\delta}\equiv3^k\bmod8\). Hence
\[
      v_2\big(U_2(k+\delta)-U_2(k)\big)=4+v_2(\delta).
\]
At 3 the polynomial in \(x=2^k\) similarly has a unit slope and \(v_3(2^\delta-1)=1+v_3(\delta)\), giving that valuation for the change in \(U_3\). Both elementary valuation formulas follow by repeated binomial expansion from \(9=1+8\) and \(4=1+3\). At 11, write \(z^{10}=1+11q_z\). If \(\delta=10\cdot11^j d\), \(11\nmid d\), then the change divided by \(11^{j+1}\) reduces to \(d\sum_z h_z z^t q_z\bmod11\). Its valuation before division is exactly \(j+1\).

**FINITE-EXACT base table.** Across the short words the passing triples cover all \(16\cdot3\cdot11=528\) possible base addresses. The [exact selector](reflected_selector.py) visits \(|u|+|v|\) in increasing order, takes \(u\) empty or starting in 1 and ending in 0, and takes \(v\) empty or starting in 0. It stops when coverage is complete at length 11. Its first-hit table uses 193 distinct pairs \(u,v\). For each pair in the table the replay also checks the heights on both sides directly at widths 7 and 8. Start at the table entry for \(D\), then lift a digit at a time, initially using step 10. Testing the \(p\) choices \(k+j\,\mathrm{step}\) realizes exactly once each possible next digit, by the preceding valuations. Multiply the step by \(p\) afterwards. Finishing one prime before starting the next preserves all digits already chosen. At the end, adding complete periods makes \(k\ge\max(1,a,b)\), so the omitted even and ternary bases have vanished to the requisite precision. This proves the theorem.

## The exponent-61 perfect number

Put \(E=2^{60}(2^{61}-1)\). For example \(u\) empty, \(v=0110111\), \(t=4\) yields coefficients in increasing base order
\[
 (15297102,-199655540,211831488,673706094,-1443258968,774840978).
\]
One selector output is \(k=5124015136689790440883624923261956894\), giving \(N\equiv E\bmod 2^{60}3^{20}11^{11}\). There is a smaller description for just the full binary expansion: for \(u\) empty and \(v=01\) the coefficients are \((1982,-10988,7488,18998,-30440,13122)\). At \(k=107540005926170925106318721614086060\) they give \(N\equiv E\bmod 2^{121}\). Both congruences are evaluated by integer modular exponentiation. Neither enormous width passes the physical size test below.

**PROVED size restriction.** Remove leading zeros from \(s\). Each removed zero and its paired final one constitute an ordered source and sink and hence preserve both heights. For the empty word the midpoint is 14. For a remaining word of length \(l\ge1\), the exterior order has \(m=2l+4\) sites; its first site loses to both ports and its last beats both ports. For either port, the two extreme sites and any *even* subset of the \(m-2\) internal sites form a directed odd cycle through that port, in increasing spine order. This gives \(2\cdot2^{m-3}\) distinct cycles. In the tournament Hamiltonian path expansion each one contributes two by itself, in addition to the empty packing. On the other hand the order of the two ports and an allocation of sites to their three intervening increasing runs determine the entire Hamiltonian path. Thus on both sides
\[
                     1+2^{2l+3}\le H\le2\cdot3^{\,2l+4}.
\]
The one-sided lower bound uses only the singleton terms of the [odd-cycle packing formula](../pfaffian_pentagon_boundary_20261129/BOUNDARY.md). An exact midpoint \(E\) requires \(36\le l\le58\). This separates feasible flank lengths from all large-width modular lifts.

**FINITE-EXACT.** Every effective word in this length interval with at most **seven** maximal constant runs misses \(E\). The numbers of words examined by run count, from one through seven, were \(23,1058,24311,371910,4257484,38852198,293949568\). Their sum is 337,456,552. For fixed length \(l\) and run count \(r\) the expected number is \(\binom{l-1}{r-1}\), since the leading bit is one. The best congruence seen was 27 midpoint bits. Independently, the 193 templates selected by the local atlas give 4,439 choices of width in the feasible interval, none with midpoint \(E\). These are exclusions of search families; an effective reflected word at this midpoint would have at least eight constant runs.

A word of physically feasible size, selected by midpoint proximity, is
`111101111111000000000010000000111111`. Its length is 36 and the tournament has 78 vertices. Its exact midpoint is 2,658,456,429,761,041,034,353,199,774,276,253,068, exceeding $E$ by 438,191,209,289,698,507,158,322,410,892 (relative difference $1.6483$ parts in ten million). The two endpoints are exactly this midpoint minus and plus one. Selection used floating point to rank words and the [integer transfer](../pfaffian_pentagon_boundary_20261129/reflected_ports.py) for the stated values.

The [run search](selector_runs.cpp) traverses prefixes once, maintaining the forward three-run counts on the growing left flank and backward terminal counts on its reflected complement. A fixed 18-by-18 matrix inserts the central four sites in the two possible port orders. Their empty middle runs contribute a unit each, and nonempty middle runs contribute twice to twice the midpoint. Arithmetic modulo \(2^{64}\) suffices: no tested word agreed with \(2E\) modulo \(2^{64}\). All widths are actual vertex multiplicities in this search.

Run in this directory:

~~~sh
python3 -B reflected_selector.py
c++ -O3 -std=c++17 selector_runs.cpp -o /tmp/chanpak-reflected-runs
/tmp/chanpak-reflected-runs 7
~~~
