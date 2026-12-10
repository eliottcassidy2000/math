# Infinitely many Lonely Runner phase collisions from Farey gaps

For each **odd \(n\ge7\)** let
\[
A_n=\{4,8,\ldots,4(n-1),n\},\qquad B_n=\{4,8,\ldots,4(n-1),3n\}
\]
be primitive sets of \(n\) positive speeds. Use the Lonely Runner threshold \(1/(n+1)\), and count good phases on ordinary rational grids. The two sets have **identical positive-length components** for every such \(n\). They have the same count on **every** rational grid and different isolated phases exactly when \(n\not\equiv5\pmod6\). In the collision cases they exchange just one reflected pair, at reduced denominator \(4(n+1)\). This includes the [thirteen-speed collision](riemann_lrc_actual_grid_census_phase_collision_20261210.md) and gives infinite families in both residues \(1,3\bmod6\). It does not assert a counterexample to loneliness.

## Farey description of the core

Put \(N=n+1\). For the unscaled core with speeds \(1,\ldots,n-1\), the bad sets are open intervals about fractions \(a/b\) with \(b\le n-1\), with radius \(1/(Nb)\). After reducing a fraction it suffices to keep the interval coming from its reduced denominator, since that one is largest. No such interval reaches a different reduced fraction of denominator at most \(n-1\): their separation is at least \(1/(b d)>1/(Nb)\) when the other denominator is \(d\). Thus between consecutive fractions \(a/b<c/d\) of Farey order \(n-1\), only their two own bad intervals matter.

For these neighbours \(bc-ad=1\), \(b+d\ge n\), and the uncovered length is
\[
\frac{N-b-d}{Nbd}.
\]
These standard Farey-neighbour facts also follow by inductively inserting the mediant when its denominator enters the order; if \(bc-ad=1\), every strictly intermediate fraction is a positive integral combination of the two numerator-denominator vectors and so has denominator at least \(b+d\). Positive gaps therefore have \(b+d=n\), with mediant \(k/n\), \(k=a+c\), and are exactly
\[
x=\frac{k+\delta}{n},\qquad -\frac1{Nb}\le\delta\le\frac1{Nd}.
\]
The zero-length gaps have \(b+d=N\) and consist of the mediant \(k/N\). Their numerators are precisely the units modulo \(N\) other than \(1,N-1\). To see this, for any unit \(k\) the parent left denominator \(b\) is the unique inverse of \(k\bmod N\) in \([1,N-1]\); take \(d=N-b\) and the numerators determined by \(bk-aN=1\), \(c=k-a\). The parents are present at order \(N-2=n-1\) unless \(b\) or \(d\) equals \(N-1\), which is exactly when \(k=\pm1\bmod N\). If both are present they are neighbours because their determinant is one and their sum denominator is \(N\). This accounts for every singleton, including those near 0 and 1 by the usual two endpoint representatives of the circle.

## The two extra gates agree on all positive core gaps

The scaled core is obtained by \(t=(x+j)/4\) for \(j=0,1,2,3\). On a positive gap as above, \(nt=(k+jn+\delta)/4\), with \(|\delta|\le1/N\); the \(3n\)-gate instead uses three times this value. If \(k+jn\equiv0\pmod4\), both distances are at most \(3/(4N)<1/N\) and both gates reject the whole closed gap. Otherwise, both centers are at least \(1/4\) from an integer, and the variation is at most \(3/(4N)\). Since \(N\ge8\), \(1/4-3/(4N)>1/N\), so both gates accept the whole closed gap. In particular no new isolated points are made by clipping an interval.

## The swapped pair and the exact modulus condition

Write \(M=4N\). All isolated points of the core are \(t=a/M\) with \(a\in(\mathbb Z/M)^\times\), \(a\not\equiv\pm1\pmod N\). Indeed \(k\) is odd and coprime to \(N\), so all four lifts of each permitted \(k/N\) have full denominator \(M\). Put \(r=na\bmod M\). Multiplication by \(n\) is invertible modulo \(M\) and leaves this set of permitted numerators invariant because \(n\equiv-1\pmod N\). The \(n\)-gate rejects precisely the permitted \(r\) at signed distance less than 4 from 0; the \(3n\)-gate uses \(3r\) instead.

* If \(3\nmid N\), the first gate rejects \(r=\pm3\) (the unit possibilities \(\pm1\) are excluded already). The second rejects \(r=\pm3^{-1}\bmod M\) (the preimages of \(\pm3\) are \(\pm1\), excluded). Both pairs are permitted: 3 cannot be \(\pm1\bmod N\) for \(N\ge8\), and neither can its inverse. The pairs are disjoint: otherwise \(9\equiv\pm1\bmod M\), impossible for \(M\ge32\). Thus the good sets differ by exchanging these two reflected pairs in the \(r\)-coordinate, or by multiplying both pairs by \(n^{-1}\) to read the true time numerators. The remaining isolated number on each side is \(4(\varphi(N)-2)-2\), all with denominator \(M\). Equal ordinary counts on every grid follow, since the positive components already agree and an isolated point of denominator \(M\) counts precisely on grids with \(M\mid q\).
* If \(3\mid N\), the first gate rejects no permitted point. For the second, solve \(3r\equiv\pm3\bmod M\), that is \(r=\pm1+jM/3\) for three lifts of each sign. The lift \(j=0\) is excluded; the other two are not \(\pm1\bmod N\), because \(N/3\ge4\). Both are prime to every prime factor of \(M\) other than 3. If \(9\mid N\) both are also prime to 3; otherwise one of the two is. Thus the second gate rejects four points if \(9\mid N\), and two otherwise. These are distinguished by the ordinary grid at denominator \(M\).

For \(n=13\), \(M=56\) and the swaps in time are exactly \(\pm17/56\) versus \(\pm23/56\). More generally this arithmetic family shows that the isolated-phase ambiguity is not an exceptional feature of a fixed number of runners.
