# An independent midpoint move on the shared 29 edge

**PROVED.** A single physical arc can create four consecutive odds in two parallel realizations on the two backgrounds, with the two midpoints four apart. A 19-site example gives 603189, 603191, 603193 and 603195. A logarithmic inverse tests every apex-incident arc in the two shared-edge charts and excludes the exponent-61 target. [Carry inverse and proof](PORT-CARRIES.md)

The two self-converse 29-path classes on the edge shared by the cyclic and transitive blue triangles can be given apex contacts with identical external response and different absolute counts. One choice changes 91 paths to 95. An independently marked physical arc then has gain exactly two on either background. At every positive number of switchable blocks this gives a grid of independent changes, and every natural size-five/six block can be tested by an exact receiver grammar. The exponent-61 crossing remains open outside the families below.

## The shared-edge switch

Use the [October atlas masks](../merged_metagraph_black_quotient_bridges_20261020/census.py). Write the old core as \(R\), give it one apex beating the sites of a mask \(U\), and use the [inherited seven-coordinate profile](../chanpak_movable_exact_windows_20261114/MOVABLE_TRIPLES.md). Here \(h,f\) count Hamiltonian paths and ordered two-path covers (an empty part is allowed). For a cover, \(P\) counts those whose second part starts in \(U\) and \(Q\) counts those whose first part ends outside \(U\). Of the full paths, \(S\) end in \(U\) and \(T\) start outside it. The absolute count after the apex is inserted is \(K\).

| Old core | Apex beats | \(h,f,P,Q,S,T\) | \(K\) |
|---|---:|---|---:|
| 43 | 57 | 29, 320, 198, 93, 20, 9 | 91 |
| 50 | 51 | 29, 320, 198, 93, 20, 9 | 95 |
| 43 | 6 | 29, 320, 93, 198, 9, 20 | 91 |
| 50 | 12 | 29, 320, 93, 198, 9, 20 | 95 |

**FINITE-EXACT.** Among the 128 apex contacts of these two classes the displayed two profile collisions are the only ones with different \(K\). Masks 43 and 50 are the actual [two 29-path owners of the common blue edge](../metagraph_interacting_blocks_20261129/TRIADS.md). The switch selects the background for the physical flip. Moving along the blue edge is a complement-line operation and is not needed to be a single arc itself.

For two nonempty cores in ordinal order sharing one apex, denote their profiles by \((h,f,P,Q,S,T,K)\) and \((j,w,p,q,s,t,k)\). Their new profile is
\[
(hj,fw,Pw+hp,fq+Qj,hs,Tj,\,jK+hk-hj+Pq+St).
\]
This is the [shared-apex join identity](../chanpak_movable_exact_windows_20261114/MOVABLE_TRIPLES.md) with the constant terms collected. Thus a shift of four in one absolute count survives every outside ordinal context, scaled by the product of the other ordinary core heights. The marked arcs stay on their original sites.

## Independent switches and gain

Use the [single-arc flip from atlas mask 50 to 58](../metagraph_interacting_blocks_20261129/NEUTRAL-FLIP.md). With apex row 17 its two profiles are \((29,320,132,225,6,15,133)\) and \((29,320,128,227,6,15,131)\). Place any nonempty pointed tournament of profile \((j,w,p,q,s,t,k)\) to its right, and a transitive wing of binary address \(X\) to its left, retaining one common apex. The exact physical gain is
\[
 H_B-H_A=2\{j(X-1)-2q\}.
\]
The apex-augmented count \(k\) affects each endpoint by \(29k\) and disappears from the gain. In particular each switch above is a new midpoint adjustment.

For \(r\ge1\) concatenate \(r\) of the 29-path backgrounds, selecting either of the first two rows independently at each place. Let \(j=29^r\), \(w=320^r\), and let \(q_0\) be their common right endpoint-cover count. Append a transitive tail of binary address \(Y\), replacing this last count by \(wY+q_0\) and preserving \(j\). For either \(e=\pm1\), choose
\[
 2wY\equiv-e-2q_0\pmod j,\qquad
 X=1+\frac{2(wY+q_0)+e}{j}.
\]
A whole progression of nonnegative \(Y\) works since \(\gcd(640,29)=1\). The address \(X\) is even and positive. The resulting fixed physical gain is \(2e\) for every switch choice. Turning on one switch adds exactly \(4\cdot29^r\) to the midpoint. Thus each such address pair supports \(r+1\) equally spaced distinct midpoints, with \(\binom r\ell\) switch settings producing the \(\ell\)-th. For \(r=1,e=1\), \((X,Y)=(184,8)\) gives 157,955,734 and 157,955,850. This supplies a genuine independent mode, with spacing growing with the number of copies.

## Arbitrary right receivers

Fix \(j\), an even target \(E\), and a gain sign \(e\). An arbitrary pointed receiver to the right must have
\[
 q=\frac{j(X-1)-e}{2},\qquad X\text{ even}.
\]
The first endpoint equals
\[
 L(X)+29j(g(X)-1)+29k+6t,
 \qquad L(X)=104j+132q+(320q+225j)X.
\]
Here \(g(0)=1\), \(g(2u)=g(u)+u+(u\bmod2)\), and \(g(2u+1)=g(u)\). For the required endpoint take \(H_A=E-e\). The apex paths starting with the apex contribute \(j-t\). Every other valid insertion corresponds to a cover counted by \(q\). Hence \(j-t\le k\le q+j-t\) and \(k\) is positive odd. With \(1\le g(X)\le X+1\), all possible endpoint heights lie in
\[
 [L(X),L(X)+29jX+29(q+j)+6j].
\]
These intervals are strictly separated as even \(X\) increases: the next lower endpoint increases by \(640q+320jX+1222j\). Therefore at most one \(X\) works. Its integer quadratic inverse comes from \(160j X^2+(131j-160e)X+38j-65e\le E\). At \(X=2\) this implies \(j\le(E+385)/940\). All of this applies without an order limit or a topology assumption on the right receiver. For \(X=0\) unit gain is possible only at \(j=1,q=0\), yielding the old small count.

**FINITE-EXACT arithmetic, followed by an all-orders decision.** At \(E=2^{60}(2^{61}-1)\) among all odd \(j\le150\), only 9 and 51 survive these inequalities and the integral equation \(29k+6t=E-e-L(X)-29j(g(X)-1)\). At \(j=9\) the required row is uniquely
\[
 (X,q,t,k)=(42966847617037446,193350814276668502,2,112542354208576095).
\]
For this fixed \(q,t\) the actual height-nine receivers give only the two choices 123449713235177043 and 130355099459343775 for \(k\). The four potential rows at height 51 also fail. Consequently **no right tournament of any order with height at most 150** hits the perfect target in this row-17 construction.

## Exact inverse by strong components

Every tournament splits uniquely as an ordered list of strong components. If the first component has one of the known profiles \((h_s,f_s,p_s,q_s,s_s,t_s,k_s)\) and the remaining height is \(j'\), the whole profile forces
\[
 j=h_sj',\qquad q'=(q-q_sj')/f_s,\qquad t=t_sj',\qquad
 k=j'k_s+h_s k'-j+p_s q'+s_s t'.
\]
Only nonnegative integral \(q'\) continue. With \(q>0\) this strictly decreases the address since \(f_s\ge2\). At \(q=0\) every old site is beaten by the apex, since a singleton outside its outneighbors would itself supply a first-path endpoint. Then \((t,k)=(0,j)\). For a specified realizable height this terminal condition is sufficient. If the entire right tournament is transitive, \((t,k)=(q\bmod2,g(q))\). In particular extra transitive sinks with zero contact address have no effect. One may allow an empty remaining suffix at \(j'=1,q'=0\) in this recurrence: appending a singleton sink beaten by the apex realizes the same projected coordinates. Thus an unbounded number of singleton components never creates an unbounded search.

To apply the recurrence for height 9 or 51 one needs only strong components of heights 3, 9, 17 and 51. By [Busch's lower bound](https://doi.org/10.37236/1141), every strong tournament of order at least nine has more than 51 paths; see the [previous fixed-height reduction](../chanpak_crossing_scales_20261115/FIXED_COUNT_TIGHTNESS.md). The complete order-eight atlas suffices. At 9 the two strong five-site components are precisely the two mixed nine-path classes. At 51 there are eight strong classes of order seven and four of order eight. The decoder considers all contacts on every eligible component.

**FINITE-EXACT in an infinite grammar.** Enlarge the receiver to *any ordered list* of singleton components and arbitrary strong components with respective Hamiltonian counts in \(\{5,9,13,17,29\}\). This contains the user-selected mixed owners of masses 13, 9 and 9, both 29s and the two different closures of the shared edge, as well as every other strong class at the listed counts. The cutoff on \(j\), with no bound on tournament order, leaves 384,946 distinct products. The arithmetic inverse leaves 28,248 candidate \((j,e,X,q,t,k)\) rows at 3,230 heights. The exact component recurrence rejects all of them. Restricting the alphabet to \(\{5,17,29\}\) alone gives 5,749 products and 396 arithmetic candidates at 33 heights. This exclusion applies with the marked 50-to-58 flip and its apex mask 17; different active masks or right-component alphabets have separate inverses.

Run `python3 -B ports.py` and `python3 -B ports_grammar.py` from this directory. They use the [Session 67 ordinary class lists](../session67_metagraph_enumeration_information_20261026/session67-root/output), enumerate apex contacts by endpoint subset DP, and exercise the inverse on both positive midpoint controls.

## Moving the active mask

**FINITE-EXACT in an unbounded-order family.** Keep the same physical 50-to-58 arc. Permit all 64 apex masks on the active core, any positive left transitive address, and an arbitrary right tournament of any order with any ordinary height between 3 and 73. None hits the exponent-61 midpoint. All strong components in this range have order at most eight, by Busch's bound. The initial heights 7 and 21 have no component product and contribute no cases.

For the active profiles denote the common first coordinates by \(h,f\) and the remaining differences by \(\Delta P,\Delta Q,\Delta S,\Delta T,\Delta K\). After fixing \(j,t\), the parity \(b\) of the left address and sign \(e\), the gain equation is
\[
 \Delta P\,q+j\Delta Q\,X=2e-j\Delta K-\Delta S\,t-j\Delta T\,b .
\]
For the two constant profiles there is no gain. In the two other exceptional masks, 1 and 62, \(\Delta Q=0\): the residual equation has no nonnegative integral \(q\) at \(j>1\). In every other case write \(q=(aX+c)/m\) with \(m=|\Delta P|>0\). If \(a<0\), nonnegativity bounds \(X\) directly. Otherwise multiply the endpoint formula by \(m\). Omitting \(hj(g(X)-1)+hk\) gives a quadratic lower bound in \(X\); adding \(hjX+h(q+j-t)\) before multiplication gives a quadratic upper bound. Both have positive leading coefficient and are nondecreasing on nonnegative feasible addresses. Integer square roots give the entire finite interval where the target lies between them. Check exact parities, address divisibility, the required odd \(k\), and then the component decoder above. The shared-edge heights \(3,5,9,11,13,17,29\) leave just four arithmetic candidates. The whole range through 73 leaves 36 prior to the decoder, which rejects them all.

Run `python3 -B ports_masks.py`. The finite anchor at 157955734 is recovered uniquely in the height-29 test. This argument leaves other active physical arcs, larger arbitrary receiver heights, and other flank arrangements open.
