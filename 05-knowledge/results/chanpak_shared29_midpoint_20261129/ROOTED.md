# A flat 29-derived flip and a second physical arc with programmable gain

**PROVED with finite-exact seeds.** The same marked 29-to-29 arc can acquire a permanent gain of two. After two common vertex additions its endpoints have 161 and 163 Hamiltonian paths, and three identical rooted statistics. Every binary continuation of arbitrary length keeps the gain. One further marked arc then gives an *independent* midpoint change of exactly two at infinitely many sizes. This second adjustment has a sharp positional restriction. At the exponent-61 target, every potential exact witness in this family would have to be isolated from all changes of absolute midpoint at most one billion made by toggling any one appended root contact. Whether an isolated exact witness exists remains open.

## From the six-site edge to a flat differential

Start from the [neutral physical reversal](../metagraph_interacting_blocks_20261129/NEUTRAL-FLIP.md) from October mask 50 to mask 58, changing only sites 3 and 5. Attach two vertices successively with outgoing masks 44 and 110 on the sites already present. Mark site 6 as the root. The resulting outgoing adjacency rows are
\[
 (238,76,56,48,227,2,44,110),\qquad
 (238,76,56,16,227,10,44,110).
\]
Use the [inherited rooted registers](../chanpak_moving_root_and_module_interfaces_20261128/README.md) \((h,e,u,g)\). They count all Hamiltonian paths, those ending at the root, ordered path covers of two slots whose second slot starts at the root (the first may be empty), and Hamiltonian paths after deleting the root. The two states are \((163,23,299,59)\) and \((161,23,299,59)\). For the fixed 50/58 labeling, this is the first extension admitting a common root with gain two and equal \(u,g\). Through two additions, even allowing the initial values of \(e\) to differ, exactly four labelled choices of masks and root qualify. All four have the same full two states. The complete universes are one original pair, 64 one-site extensions and \(64\cdot128\) two-site extensions with all possible root choices. The [earlier 15/17 flat carrier](../chanpak_unit_gap_dyadic_gate_20261128/README.md) uses different sites and different registers.

Append a sink for bit zero. For bit one append a vertex beating just the root. The two actions are \((h,0,2u,g)\) and \((h-e+u,g,2u-g,g)\). Thus the gain on sites 3 and 5 stays two under every word. The midpoint follows the same registers from \((h_0,e_0,u_0,g)=(162,23,299,59)\). Changing one appended bit toggles just its arc to the root. This gives two distinct physical switches with zero mixed difference between them, for every assignment of the other bits.

## Exact interaction of the appended bits

Write the chronological bits from low to high in \(x=\sum_i b_i2^i\), and set \(A_j=\sum_i b_i b_{i+j}\). Define
\[
 q(x)=A_1+\sum_{j\ge1}2^{j-1}A_j,\qquad
 M(x)=h_0-e_0 b_0+u_0x-gq(x).
\]
Indeed, before bit \(j\), the split register is \(2^j u_0-g\sum_{i<j}2^{j-i-1}b_i\). A one adds this register minus \(e_0\) at the first site or \(gb_{j-1}\) later. Summing gives the formula. The second finite difference for any two *appended* contacts at distance \(d>0\) is exactly \(-59(2^{d-1}+[d=1])\). Consequently two such additional switches can never both retain their separate gains under each other's reversal. Independence between the original six-site switch and an appended contact is exact. The same distinction applies to the full tournaments on the same vertex set, after terminal zeros are added if necessary.

For a zero bit at position \(i\), let \(p=x\bmod 2^i\), let \(v\) be its reversal in exactly \(i\) bits, and put \(y=\lfloor x/2^{i+1}\rfloor\). Write \(\pi(t)=t\bmod2\). The midpoint change on switching the bit to one is
\[
 d=u_0 2^i-e_0[i=0]-g\{v+\pi(v)+y+\pi(y)\}.
\]
The left and right halves count the same distance weights. In particular the exceptional double weight next to the gate accounts for the two parity terms. To prescribe a change at \(i>0\), it suffices that \(u_0 2^i-d\) be a nonnegative multiple of \(2g\). Take \(p=0\) and \(y=(u_0 2^i-d)/g\), which is even. This condition is necessary as well. With \(d=\pm2\), the positive sign occurs precisely at \(i=57\bmod58\), and the negative sign at \(i=28\bmod58\). Indeed \(u_0=4\bmod59\), and 2 has order 58 modulo 59, since \(2^{29}=-1\bmod59\), 29 is prime and \(2\ne-1\bmod59\). At site zero neither unit gain is possible by the same formula.

For example at \(i=28\) and address \(730346461622960128\) the midpoint is \(218373591992798594070\). Toggling this contact subtracts two while toggling the original arc adds two in either background. The four labelled tournaments realize three consecutive odd heights. They are an actual two-arc square.

## Which perfect midpoints can have this second unit switch?

For a nonempty word of effective width \(n\), remove terminal zero bits. At each step \(g\le u_j-(u_0-g)2^j\), \(u_j\le u_0 2^j\), and \(0\le e_j\le g\). Therefore
\[
 (u_0-g)x\le M(x)-h_0\le u_0x .
\]
For \(E_p=2^{p-1}(2^p-1)\) and \(p\ge9\), these bounds put a witness with midpoint \(E_p\), or \(E_p\pm2\), at width \(2p-9\) or \(2p-8\).

If an appended contact has change of magnitude two, its furthest one must lie to its right. Give the word with its gate turned on the width \(n\), and put \(\ell=n-1-i\). The signed sum in braces in the gain formula is \((299\cdot2^i\mp2)/59\), greater than \(5\cdot2^i\) and less than \(8\cdot2^i\) for \(i\ge1\). With \(\ell\) right-hand sites the sum is at most \(2^i+2^\ell\), and the furthest one alone contributes at least \(2^{\ell-1}\). This forces \(\ell=i+3\), hence \(n=2i+4\). At the perfect midpoint we must have \(i=p-6\). For **odd** \(p\ge9\) the two-unit physical square can therefore exist on this chart only if \(p=5\bmod58\). This necessary condition concerns a second root contact moving a perfect midpoint by two. The original arc always has gain two.

At width 113 the sharp minimum absolute gain of any appended contact is \(2^{57}\). At width 114 it is 30. In each case the minimizing position is 55. To evaluate the minimum, at each \(i\) let the left sum range over the even integers from zero to \(2^i\) (just zero for \(i=0\)). For \(\ell>1\) the right sum of a width-\(\ell\) suffix ranges over the evens from \(2^{\ell-1}\) to \(2^\ell\); for \(\ell=1\) it is two, and for \(\ell=0\) zero. All intermediate choices are attained. Choose the nearest value to \((299\cdot2^i-23[i=0])/59\) in the resulting progression. This covers a change at the leading bit by using the member with the bit on.

## Recovering a word from its midpoint and a second gain

For prescribed \(M(x)=E\) with bit \(i\) zero and prescribed secondary gain \(d\), define
\[
 a=2^i,\quad K=(u_0a-e_0[i=0]-d)/g .
\]
It must be a nonnegative even integer. Then \(y=K-v-\pi(v)-\epsilon\) with \(\epsilon=0,1\), discarding negative values. There is only one low prefix for a given \(v\). Its midpoint \(h_p=M(p)\) is between \(h_0\) and \(h_0+u_0a\). After the zero at the chosen site, the suffix starts in the state \((h_p,0,2(u_0a-gv),g)\), so
\[
 E=h_p+2(u_0a-gv)y-gq(y).
\]
Put \(F(v)=2(u_0a-gv)(K-v)\). Since \(0\le q(y)\le y\) (also follows inductively from a seed \(u=g,e=0\) in the transfer), we get the complete bracket
\[
 E-h_0-u_0 a\ \le F(v)\le E-h_0+4u_0a+gK .
\]
On \(0\le v\le\min(a-1,K)\) this quadratic decreases with slope magnitude at least \(2(u_0-g)a+2g\max(0,K-a)\). The interval width divided by this lower bound is less than four, for the actual \(u_0=299,g=59\). Hence at most four candidate integers \(v\) and two suffixes per candidate suffice per bit position. The other endpoint requires \((u_0-g)2^i\le E+d-h_0\), so there are logarithmically many positions. The [exact inverse](second_arc.py) iterates over all of them. It does not impose a word-length or alternation cutoff.

**FINITE-EXACT.** At \(E_{61}\) we enlarged \(|d|\) to **every value from zero through one billion**, allowing the target at either setting of the second switch. Both words have effective widths 113 or 114 by the height bounds. The full contact intervals leave only width 114 and site 55. For a band \(|d|\le D\), let \(K_{\min},K_{\max}\) bound all possible \(K\). Use the lower and upper quadratic envelopes above with \(E\pm D\) and the respective extreme \(K\) values. This leaves \(32489020261577386\le v\le32489020278526539\). At either setting of the contact, the suffix starts with split register \(u'\) and \(e'=0\) or \(g\). Its address lies between \((E-h')/u'\) and \((E-h')/(u'-g)\), with the lower endpoint rounded up and the upper down. The recurrence additionally gives \(u'y=E-h'\pmod g\). Of 33,412,976 candidates in the gain and height bounds, 566,330 pass this congruence, and none hits. This proves the isolation statement in the opening paragraph. The unrestricted integer attainment question on this flat chart remains open.

Reproduce from this directory with the following commands.

~~~sh
c++ -O3 -std=c++17 rooted_seeds.cpp -o /tmp/shared29-seeds && /tmp/shared29-seeds
python3 -B second_arc.py
c++ -O3 -std=c++17 nearby_edit.cpp -o /tmp/shared29-nearby && /tmp/shared29-nearby 1000000000
~~~
