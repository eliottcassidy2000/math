# Fresh Collatz joins at high ternary valuation: interleaving changes exponential to linear order

[Shannon's exact one-switch gate](https://github.com/eliottcassidy2000/math/blob/6a4e82d45eb1f00fc8d210c3ee8c4db0815e2dba/research/collatz-one-switch-fresh-join-exponential-delay-and-exact-gate.md) shows that, at the first odd landing of an odd seed \(n\) with \(v=v_3(n)\), a smaller fresh inverse arm of the form \(E^a O^h\) needs at least \(3^v+1\) initial doublings. Here \(E\) is inverse doubling, \(O\) inverse odd, and letters are in **reverse chronology**, starting from the landing.

**Result.** For every \(v\ge0\), and for **each** of the two possibilities \(n/3^v\bmod3\), there is an infinite progression of positive odd seeds of that exact valuation and unit digit with a fresh smaller join at the first landing using \(O(v+1)\) reverse steps. More precisely the reverse word
\[
 E(EO)^v E^a O^h,\qquad
 a=1\ \text{for unit digit }1,\quad a=5\ \text{for unit digit }2,
\]
works with the least positive \(h\) satisfying \((3/2)^h>3\cdot2^a(4/3)^v\). Its length is \( (2+\log(4/3)/\log(3/2))v+O(1)\). On those **same actual seeds**, any one-switch rival is still subject to the exponential lower bound (if it exists at all). This does not assert that the new progression contains the more finely optimized one-switch progression studied in the earlier note.

Conversely, **every** fresh smaller branch at the first landing from any seed of valuation \(v\), with completely unrestricted inverse words, has length at least \(\lfloor(v+1)\log_2 3\rfloor+3\). Thus linear order is the sharp attainable order over high-valuation seeds in each first-unit cylinder once interleaving is allowed.

## Construction: remove one ternary digit per return to the positive reference

For \(y=(3n+1)/2\), the first fresh inverse must be even, hence gives \(3n+1\). A reverse \(EO\) takes \(z\) to \((4z-1)/3=1+(4/3)(z-1)\). Starting at \(3n+1\), perform \(v\) such returns. They are integral because \(z-1\) retains at least one factor of 3 at every required step. For \(u=n/3^v\), the landing before the last even run is \(z=1+3\cdot4^v u\).

An odd inverse step sends \(z+1\) to \(2(z+1)/3\). After the last \(a\) doublings and \(h\) odd inverses the proposed smaller start is
\[
 m=(2/3)^h(2^a z+1)-1.
\]
The residue condition for all these steps to be integral is exactly
\[
 2^a4^v u\equiv-(2^a+1)/3\pmod{3^{h-1}}.
\]
For \(a=1\) the required unit residue is 1; for \(a=5\) it is 2. Both right sides are units. Choose the resulting single residue class of \(u\), combine with oddness (or a compatible prescribed dyadic ascent cylinder), and take \(n\) sufficiently large. The \(h\) condition makes the coefficient of \(n\) in \(m\) strictly smaller than 1 and positive. Thus \(1\le m<n\), all intermediate inverse heights are also positive, and the final incoming edge at \(y\) is the fresh even edge. For a fixed word all its intermediate affine slopes relative to \(n\) are distinct by the unique powers of 2 and 3, and none of its inverse intermediate slopes equals the original seed slope 1: after the first even inverse the slopes have form \(3\cdot2^j/3^s\), with \(s\le j\). Excluding finitely many initial candidates gives genuinely disjoint histories up to \(y\). The original first step is an ascent, so the join occurs before its first drop.

## Lower bound: short inverse prefixes cannot leave the positive reference

After the forced even inverse, \(z_0=3n+1\equiv1\bmod3^{v+1}\). Consider any inverse prefix after that edge with \(h'\) steps and \(s'\le v+1\) odd inverses. It is integral on \(z_0\) iff the same prefix is integral on the fixed reference 1, because the inverse integrality test only uses the input modulo \(3^{s'}\). On the reference, all intermediate heights are positive (every integral inverse of a positive integer is positive). Let the reference preimage be \(p\ge1\). Its forward path to 1 reads \(1=(3^{s'}p+c)/2^{h'}\) with \(c\ge0\). Therefore \(2^{h'}/3^{s'}\ge p\ge1\). On the real seed's inverse path, the endpoint is \(p+(2^{h'}/3^{s'})3n\ge3n+1\), not smaller than \(n\).

So successful smaller rivals require at least \(v+2\) odd inverses after the initial even edge. At the prefix that attains \(v+1\) odd inverses its forward carry \(c\) is strictly positive, hence \(2^{h'}>3^{v+1}\) and \(h'\ge\lfloor(v+1)\log_2 3\rfloor+1\). Add the initial even edge and at least one further odd inverse to prove the lower bound. This uses a **positive** reference at 1 and an exact shared 3-adic address, rather than comparing approximate sizes at unrelated seeds.

Examples of the two upper constructions (unit digits 1 and 2):
```text
v   h(a=1)   h(a=5)     total on digit 1, digit 2
0     5        12                 7, 18
1     6        12                 10, 20
2     6        13                 12, 23
3     7        14                 15, 26
```
The finite sizes in this illustrative table come from the exact inequality \(3^h3^v>2^{h+a}3\cdot4^v\), or equivalently from the original ratio criterion; the original ratio controls if a numerical approximation is near the threshold.

Archive transfers: [shared ternary cylinders](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md) keep the actual forward and reverse address; [one signed table mark](https://github.com/eliottcassidy2000/math/commit/83eb57fa56233b3ff1243270908ef86c2ac00656) prevents mistaking an eventual merge for an early join; [prime-power phase saturation](https://github.com/eliottcassidy2000/math/blob/1dea95b3fc9201faaa4b106c957b778730ae1847/research/collatz-repeated-growth-ternary-saturation-and-finite-fresh-join-frontier.md) explains when new repetitions stop creating new fixed-depth congruences. The construction and its lower bound do not show that all lifts of a valuation cylinder have such a rival.
