# From a neutral six-site flip to an exact two-flank selector

**PROVED within the marked family below.** One of the two 29-path classes on the shared blue edge has a *different*, single physical arc reversal taking it to a non-self-converse 29-path class. Its outgoing bitmask rows are
\[
 A=(46,12,56,48,35,2),\qquad B=(46,12,56,16,35,10).
\]
Number sites from zero. Only the arc between sites 3 and 5 changes. These are the October atlas masks 50 and 58, respectively. They have the same score sequence and the same total Hamiltonian count. Their odd-cycle packing difference exchanges two pentagons for one pair of disjoint triangles, as in the [four smallest witnesses](TRIADS.md). Here the literal arc can be kept marked while an outside construction changes its gain.

## Programming the gain

Add an apex, recording the six sites it beats by a six-bit mask \(U\). Take transitive left and right wings in ordinal order about the old core. Set their incidences to the apex by the positive binary addresses \(X,Y\) of the [two-wing attachment rule](../chanpak_movable_exact_windows_20261114/MOVABLE_TRIPLES.md), with the right word reverse-complemented. For a core with profile \((h,f,P,Q,S,T,K)\), that rule counts
\[
 H(X,Y)=K+h(g(X)+g(Y)-2)+QX+PY+fXY+T(X\bmod2)+S(Y\bmod2).
\]
Here \(g(0)=1\), \(g(2v)=g(v)+v+(v\bmod2)\), and \(g(2v+1)=g(v)\). The common old Hamiltonian count and ordered two-path-cover count are \(h=29, f=320\) for both cores. Therefore their difference contains **neither** the product term **nor** either digit function. This exact cancellation makes the arc programmable. With two ordered path slots the common cover count is the diagonal value \(G(4,2)=2^6+12\cdot2^4+16\cdot2^2=320\). The replay also computes this count by summing over the subsets assigned to the first slot.

For example, let the apex beat sites 0 and 4, so \(U=17\). Then the profiles on the two sides are respectively \((29,320,132,225,6,15,133)\) and \((29,320,128,227,6,15,131)\), giving
\[
 H_B-H_A=2(X-2Y-1).
\]
The two parallel address lines \(X=2Y\) and \(X=2Y+2\) therefore have gains \(-2\) and \(+2\) for **every** positive \(Y\). For any prescribed even signed gain \(2e\) one can instead set \(X=2Y+1+e>0\). The Hamiltonian path positions and the size can vary while the flipped arc stays on the same two core sites. For \(Y=1,2,3\) on the first line, the consecutive pairs are \((1417,1419),(4029,4031),(7759,7761)\).

## Exact inversion of every positive-wing chart

Fix a prescribed even midpoint \(E\). For each of the 64 masks, choose desired gain \(d=\pm2\) and parities of \(X,Y\). The gain equation is now linear Diophantine. For the specific two cores the complete list consists of 66 nonnegative rays after congruences, with both addresses strictly positive and increasing on every ray. It has no isolated points. Profiles with a vanishing slope are also tested. Under the positive-address requirement they give no unit gain. Ignoring positivity would leave, among other possibilities, the one-wing family \(U=62,Y=0,X\) even, which is outside this search.

On a ray set \(x=X_0+at, y=Y_0+bt\), where \(t\ge0\) and \(a,b\ge2\). Let \(L(t)\) be the first core's height formula with the entire \(h(g(x)+g(y)-2)\) term removed. The inequalities \(1\le g(v)\le v+1\) follow by induction. Hence its height belongs to the interval
\[
 [L(t),\ L(t)+29(x+y)].
\]
These intervals are strictly separated. The product term alone increases by \(320(ay+bx+ab)>29(x+y)\) in the next step, and the linear terms are nondecreasing. Binary search therefore leaves at most one candidate per ray for \(H_A=E-d/2\). Direct evaluation settles it. This is an exact membership algorithm in a number of arithmetic operations logarithmic in the target per ray, with no height or address cutoff.

**FINITE-EXACT.** For \(E=2^{60}(2^{61}-1)\) only one of the 66 intervals contains its required endpoint. Its data are \(U=52\), \(X=17875289103262642\), \(Y=464757516684828699\), and gain \(+2\). The actual midpoint is **7,328,159,182,897,444,128 below** \(E\). Thus this marked flip with two positive wings misses the exponent-61 target. The same exact selector misses the perfect-number midpoints at exponents 13, 17, 19, 31, 89, 107 and 127. It recovers the integer midpoint 1418 with its literal witness. Both unrestricted Chan–Pak coverage and the exact perfect-number crossing remain open.

Run `python3 -B neutral_flip.py` in this directory. The script enumerates the 64 apex rows, computes both profiles by endpoint subset DP, solves every parity branch and compares several low-address outputs to literal counts on the full tournaments.
