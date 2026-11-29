# A physical tournament fork along consecutive odd 3x−1 iterates

**FINITE-EXACT.** There are eleven fixed positive odd integers such that two consecutive simultaneous steps of the accelerated map
\[
 D(x)=(3x-1)/2^{v_2(3x-1)}
\]
produce the three measured tournaments \(15667\to15665\to15523\). On the same labels, the first step reverses only \(\{2,3\}\) and the second only \(\{2,7\}\). At all three times compare two current integers by directing \(i\to j\) precisely when \(x_j-x_i\) is a nonzero square modulo **107**. Each time all eleven residues are distinct. [The original fork](../chanpak_1755_schoenfeld_torsion_20261129/ROOTS.md) · [Integers, two valuations per orbit and exact replay](collatz_fork.py)

For a compact encoding, translate the following three rows by 23, 11, and 9 respectively, entrywise modulo 107.

~~~text
0 1 11 37 30 86 12 15 48 29 33
0 1 10 11 14 100 49 50 4 64 56
0 1 10 86 14 100 49 28 4 64 56
~~~

For each successive pair of residues \(x,y\) in a column, take \(1\le k\le106\) with \(2^k=(3x-1)/y\bmod107\). The order of 2 is 106, as the replay checks. The largest sum of the two exponents in one column is 88. For example column 6 starts at the actual integer 35131. The CRT lift below supplies the positive initial integers simultaneously with the required exact valuations. The script tests actual iterations before counting paths.

## Why the two groups at eleven have different periods

The additive group \(\mathbb F_{11}\) has ten nonzero elements; they form the multiplicative group \(C_{10}\). Its automorphism group is \((\mathbb Z/10)^\times=\{1,3,7,9\}\cong C_4\). These four last digits are exponents of invertible power maps. Of the primes \(2,3,5,7\) below ten, 3 and 7 act by inverse generators of this group. Exponents 2 and 5 give images of orders five and two.

On residues modulo 11 the map \(x\mapsto 3x-1\) is multiplication by 3 after subtracting its fixed point 6. It has two orbits of length five away from 6. The branch \((3x-1)/2\) has fixed point 1 and multiplier 7, of order ten. The first map preserves every Paley direction and the second reverses every direction. In fact 3 is a square and 2 is a nonsquare mod 11, so under a *common* branch of valuation \(k\) all directions change exactly for odd \(k\). Along the physical fork the vertices can have different valuations.

There is a separate four-step rule for an actual tournament module. The ordered \(r\)-path-cover count of a transitive block of positive width \(a\) is
\[
 L(a,r)=\sum_{j=1}^r(-1)^{r-j}\binom rj j^a.
\]
Modulo 11 it vanishes for \(r\ge11\), and all smaller entries depend only on \(a\bmod10\). Thus in *every fixed exterior*, replacing this module by width \(3a-1\) four times restores the entire path-count readout modulo 11, including the two readings of a fixed exterior flip. On exponents the orbits are \((0,9,6,7)\), \((1,2,5,4)\), and \((3,8)\). Four is sharp for contextual observations. For a triangle with two singleton sites and a transitive module, the height is \(3+L(a,2)=2^a+1\). The orbit of width 1 gives four distinct readings because 2 has order ten. This theorem changes a block's width; the accelerated integer orbit above changes the vertex labels.

## All finite tournament itineraries on fixed integer orbits

**PROVED.** Given \(n\ge2\) and \(r\ge0\), one can choose \(n\) positive odd starting integers once so that the reductions of their first \(r+1\) states realize *every sequence of \(r+1\) labeled \(n\)-vertex tournaments* as the Paley prime varies. Each particular sequence has relative prime density \(2^{-(r+1)\binom n2}\) among primes congruent to three modulo four. This prescribes finite observations at consecutive steps. No assumption about infinite Collatz orbits or primitive-root primes is required.

Give label \(i\) a distinct positive integer \(k_i\), and prescribe valuation \(k_i\) at every one of its first \(r\) steps. With initial variable \(u_i\), its state at time \(t\) is an affine rational function \(F_i^t(u_i)\), with slope \((3/2^{k_i})^t\). The equations \(F_i^t(u_i)=F_j^t(u_j)\), one per pair and time, define distinct rational affine hyperplanes. Different pairs have different variable supports, and for a fixed pair the ratio of the two nonzero slopes takes distinct values at different times. Clear denominators. Choose a separate large odd private prime for each hyperplane, avoiding the finitely many primes where distinct hyperplanes coincide, slopes vanish, or clearing denominators changes their valuations. On the chosen hyperplane over this finite field, its intersections with all other hyperplanes cover fewer than all of its points once the prime exceeds the number of hyperplanes. Lift a remaining point modulo the prime squared to make the selected form have valuation exactly one. Every other form remains a unit at that prime.

To impose the actual integer trajectory, write \(K_j=k_0+\cdots+k_{j-1}\) for any desired word of valuations on one label. Induction gives \(3^r u=2^{K_r}x_r+A_r\), with \(A_0=0\) and \(A_{j+1}=3A_j+2^{K_j}\). Taking \(3^r u\equiv A_r+2^{K_r}\bmod 2^{K_r+1}\) forces the final quotient odd. Reducing the same congruence at each earlier \(2^{K_j+1}\) gives the corresponding odd intermediate quotient, so every valuation is exact. CRT combines this with the odd private-prime conditions; choose positive representatives. The pair differences across **all** times now have independent rational square classes, independent also of \(-1\), by inspecting the private valuations. Multiquadratic Chebotarev gives the asserted joint distribution. [Earlier one-time independent-square-class construction](../torsion_signatures_a000568_20261129/README.md) · [Milne, Chebotarev density theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

One may simultaneously require that every triple curve at every time have rational torsion exactly \(C_2\times C_2\). Add a private prime \(l\equiv19\bmod24\) for each triple and time, and prescribe the three affine states to equal \(-1,0,1\) there. Each affine slope is a unit, so this is three compatible congruences on the three separate initial integers. The curve has good reduction of order \(l+1\), four modulo eight and coprime to three. The three rational nonzero points of order two and Mazur's classification then give the claimed torsion. The spatial observables at the good sampling primes still vary. For a construction in which the vertices themselves are rational points on **one** fixed curve, see the [elliptic-point comparison](ELLIPTIC.md). [One-time torsion proof](../chanpak_1755_schoenfeld_torsion_20261129/SIGNATURE.md)
