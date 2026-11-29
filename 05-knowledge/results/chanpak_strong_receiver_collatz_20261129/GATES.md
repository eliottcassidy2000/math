# Reading a marked receiver from its Hamilton cycles and ordered path covers

**PROVED.** A single subset of nine marked sites selects a strongly connected, rigid receiver with the least positive Hamilton-cycle count allowed in each of the 33 forced cases. Its ordinary exterior heights are governed by a three-term operator on ordered path covers. The same operator produces an actual ordinary crossing at 39 receiver vertices, and gives a finite exclusion uniform in the length of an ordered spine.

## The selector and the two readouts

Choose nonempty tournaments \(B,X\) and an extra vertex \(v\). Put \(B\to X\to v\), and let \(v\) beat exactly \(M\subseteq B\) in the backbone. Write \(H\) for unrestricted Hamiltonian paths and \(Z\) for directed Hamilton cycles up to rotation. Each spanning cycle passes through \(X\) as one run ending immediately before \(v\). The remainder is a spanning path on \(B\) starting in \(M\). Hence
\[
 Z(R)=H(X)\sum_{i\in M}s_i(B).
\]
Positive output guarantees strong connectivity.

Use for \(B=A_b\) the ordered tournament with precisely its consecutive edges reversed. Set \(h_0=h_1=h_2=1\) and \(h_j=h_{j-1}+h_{j-2}+h_{j-3}\). At \(b\ge2\), its starting weights are \(h_{b-1-i}\) for \(1\le i<b\), and \(\sum_{j=0}^{b-3}h_j\) for \(i=0\). Indeed starting at \(i>0\) forces the initial descent to zero, after which every path of the remaining suffix is available. Starting at zero permits every path on the suffix except those starting at its first point. Summing gives \(H(A_b)=h_b\), including the initial sizes. For \(b=9\) the starting weights are \((37,31,17,9,5,3,1,1,1)\). With \(X\) transitive, the following masks give the indicated **exact** numbers of Hamilton cycles for every permitted receiver order.

| Forced congruence | 1 mod 2 | 2 mod 4 | 3 mod 4 | 5 mod 12 | 6 mod 12 | 7 mod 16 | 15 mod 16 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Exact cycle count | 1 | 2 | 3 | 5 | 6 | 7 | 15 |
| Mask, bit 0 first site | 64 | 192 | 32 | 16 | 80 | 208 | 88 |

These receivers contain three vertex-disjoint triangles inside \(A_9\). Each is rigid. The transitive module \(X\) has size greater than its complement because every candidate order is at least 31. Its automorphic images intersect pairwise. The union of two intersecting transitive modules is itself a transitive module. Indeed an outside vertex sees their union uniformly via their intersection, and a cyclic triangle meeting both cannot use exactly two vertices of either module. If the union contained a triangle, it would contain two vertices of one of the modules, hence all three. The union of all images is therefore a characteristic transitive set, fixed pointwise. This fixes \(X\), then its unique exterior successor \(v\), then \(B\), whose score classes have size at most two and whose arcs distinguish the members of each pair.

More generally fix any desired positive cycle count and any number \(k\) of disjoint triangles. Choose \(b\ge\max(4,3k)\) large enough. The sequence of available weights \(h_0,\ldots,h_{b-2}\) starts with ones, and each term is at most one plus the sum of its predecessors. Its subset sums fill an arbitrarily long interval. Consecutive triples of backbone sites supply the triangle packing. A transitive filling of size greater than \(b+1\) again gives rigidity at every sufficiently large total order.

## The three shifts

Let \(W_T(q)\) count ordered lists of \(q\) paths covering \(T\), with empty slots allowed. Its odd-cycle expansion sums \(2^d q^j\) over packings of \(d\) vertex-disjoint directed odd cycles of length at least three, with \(j\) total components after adding singletons. For an induced subtournament on \(S\subseteq B\), let \(p(S)\) count its Hamilton paths starting in \(M\), and \(e(S)\) the ones starting in \(M\) and ending outside \(M\). Write \(D=W_{B+v}(q)\) and define
\[
 A=q\sum_{S\ne\varnothing} W_{B-S}(q)p(S),\qquad
 C=q\sum_{S\ne\varnothing}(-1)^{|S|}W_{B-S}(q)p(S).
\]
Then for integer \(q\ge1\)
\[
 W_R(q)=C W_X(q-1)+(D-A-C)W_X(q)+A W_X(q+1).
\]
Here \(D=qW_B(q)+2q\sum_{|S|\ge2,\ |S|\text{ even}}W_{B-S}(q)e(S)\), by choosing the possible odd cycle containing \(v\).

To prove the shifts, packings without a cycle crossing between \(X\) and the exterior give \(D W_X(q)\). Every crossing cycle uses \(v\), so there is at most one. Its word is \(v\), a nonempty path on \(S\subseteq B\) starting in \(M\), and a nonempty path on \(U\subseteq X\). Its oddness requires \(|U|\equiv |S|\pmod2\). Summing \(H(U)W_{X-U}(q)\) over all \(U\), including empty, gives \(W_X(q+1)\). Weighting the same sum by \((-1)^{|U|}\) gives \(W_X(q-1)\): in the packing expansion \(U\) is a union of odd-sized components, and the signed choice marks each selected component with weight \(-1\). Take the appropriate parity projection, remove the empty choice, and multiply by the crossing-cycle weight \(2q\). This gives the formula. On a transitive filling of width \(m\), the three readings are just \((q-1)^m,q^m,(q+1)^m\). The two exterior heights are integer linear forms in \(W_R(1),\ldots,W_R(6)\) from the [51 input cases](cases.txt) and their [derivation](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md).

## Two ordinary witnesses

**FINITE-EXACT.** Use contact masks 659,670, the first exit (corner 2), and site 11. Take the eight backbone outgoing rows \((64,9,11,49,39,71,158,63)\), mask 34, and a transitive filling of size 30. The resulting 39-vertex receiver has 39 spanning cycles. It gives an actual one-arc crossing in **ordinary** Hamiltonian paths:
\[
 2658446365472365560436185118963196417
 \quad\longleftrightarrow\quad
 2658484097947673289076170675824725503 .
\]
The midpoint of interest lies strictly between the displayed heights, each within 10.58 parts per million of \(E_{61}\). These straddle the target in the reverse of the chart's prescribed assignment. In a different case, contacts 320,815, first exit, site 11, the 33-vertex receiver in the replay has 850 cycles and hits **both assigned endpoint residues modulo \(2^{16}\)**, with both actual counts below the target.

The first search uses one representative of every backbone class of orders 2 through 8 and all positive-cycle masks. The filling is an ordered join of singletons and blocks with the three evaluations in [blocks.txt](blocks.txt), of order/height (4,5), (5,11), (5,13). At backbone order eight only (4,5) is used. Permuting the factors preserves all readings. This gives **983,182,430** parameter presentations across the 51 cases, with repetitions up to isomorphism. Of these, **282,257,668** pass the cycle test. No presentation hits both assigned endpoints modulo \(2^{64}\); the largest simultaneous agreement is 16 bits. Unsigned arithmetic certifies the congruence, and exact integer replay supplies the displayed examples.

## All fillings at small cycle count on the descending spine

**FINITE-EXACT.** Now take \(B=A_b\), allow *every* positive backbone length, nonempty filling \(X\), and choice of \(M\), and impose \(1\le Z(R)\le63\). This bounds \(H(X)\le63\). Each strong component of \(X\) has at most eight vertices by Busch's bound \(H(S)\ge5^{(|S|-1)/3}\); its path count divides \(H(X)\). Strong-component joins multiply \(W(q)\) because an ordered path in each color splits uniquely at component boundaries. The exact catalogs through size eight give 67 distinct nonsingleton component profiles at these heights and 82 possible pairs of total nonsingleton order and joint evaluation vector. Singleton padding is determined by the remaining size. [Busch, 2006](https://doi.org/10.37236/1141)

For \(b\ge11\) the first \(b-9\) backbone sites all have starting weights greater than 63. All selected sites are in the last nine. To compress the unselected prefix of length \(l\), write \(w_t=W_{A_t}(q)\). A cycle crossing into the prefix uses the unique backwards consecutive edge at the interface, followed by a forced descending terminal segment of length \(k\). Each possible path on the tail closing this cycle is permitted for exactly one parity of \(k\). The exterior of the prefix includes \(X,v\); the unselected prefix dominates both. Consequently, for each shift coefficient \(K_l\),
\[
 K_l=w_l K_0+
 (K_1-qK_0)\sum_{k\le l,\ k\ \mathrm{odd}}w_{l-k}+
 (K_2-qK_1)\sum_{2\le k\le l,\ k\ \mathrm{even}}w_{l-k}.
\]
Indeed the two differences isolate the crossing-cycle contributions with one and two selected prefix vertices respectively. The recurrence \(w_0=1\), \(w_t=q w_{t-1}+2q\sum_{3\le j\le t,\ j\ \mathrm{odd}}w_{t-j}\) follows by removing the final singleton or the unique consecutive odd cycle of each possible size containing the last vertex. This argument works first as an evaluation identity for all fillings. Applying it to transitive fillings of widths one, two and three identifies the shift coefficients at \(q>1\); at \(q=1\) the zero-shift term vanishes for every nonempty filling. The coefficient recurrence there can equivalently be obtained by polynomial continuation in \(q\).

Across all 51 cases, **318,041** cycle-qualified parameter profiles remain. None gives the exact assigned pair. All 51 have at least one candidate satisfying the cycle condition. This exhausts arbitrary filling and arbitrary backbone length under the stated 63-cycle bound.

From the repository root run

~~~sh
d=05-knowledge/results/chanpak_strong_receiver_collatz_20261129
python3 -B "$d/gate.py"
python3 -B "$d/spine.py"
c++ -O3 -std=c++17 "$d/gate_search.cpp" -o /tmp/chanpak-gates
/tmp/chanpak-gates session212/cycle-levels "$d/cases.txt" "$d/blocks.txt"
~~~
