# When can the odd-leg Moore coordinate carry the multipliers 3 and 7?

**PROVED with a CITED integral-point classification.** Write
\(D(t)=(t^2+3)/4\) for positive odd \(t\), and let \(\mathcal D\) be its image. For a positive integer \(H\),
\[
 H,3H,7H\in\mathcal D\quad\Longleftrightarrow\quad H=1.
\]
At that start the four values \(1,3,7,21\) have odd coordinates \(1,3,5,9\). The start \(t=1\) is the degenerate endpoint \((1,0,1)\). Removing it eliminates every simultaneous start. Each multiplier individually admits infinitely many starts.

## An elliptic curve for simultaneous starts

**Proof.** In fact the integer \((4H-3)(12H-3)(28H-3)\) is a square for precisely one positive integer \(H\). If it equals \(s^2\), set \(u=84H-31\), \(v=21s\). Then
\[
 (u-32,u+10,u+22)=(21(4H-3),7(12H-3),3(28H-3)),
\]
so \(v^2=(u-32)(u+10)(u+22)=u^3-804u-7040\). This is precisely the displayed minimal equation of elliptic curve 4032.bd2. Its complete integral abscissas are \(-22,-18,-10,32,53,140\). Only 53 is congruent to 53 modulo 84. Hence \(H=1\), which gives \(s=15\) and \(v=315\). Membership of all three heights in \(\mathcal D\) implies the product is a square. Conversely the coordinates at \(H=1\) give all three memberships and the fourth at \(21H\). The use of the full integral-point list is essential to this proof. [LMFDB curve 4032.bd2, integral points](https://www.lmfdb.org/EllipticCurve/Q/4032/bd/2) · [LMFDB account of the rigorous computations](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q)

## Exactly one further start occupies three corners

**PROVED with CITED integral-point lists.** For positive integral \(H\), at least three of \(H,3H,7H,21H\) belong to \(\mathcal D\) if and only if \(H\in\{1,13\}\). The incomplete example is
\[
 (H,3H,7H,21H)=(13,39,91,273),\qquad (t_H,t_{3H},t_{7H},t_{21H})=(7,\text{absent},19,33).
\]
Here \(4\cdot39-3=153\). In particular 13 is the only prime start with three corners, and its occupied corners include both \(p\) and \(7p\).

**Proof.** For a subset \(I=\{a,b,c\}\subset\{1,3,7,21\}\), let \(K=abc\), \(B=ab+ac+bc\), and suppose \(s^2=\prod_{i\in I}(4iH-3)\). Then \(w=4KH-B\), \(z=Ks\) satisfy
\[
 z^2=\prod_{i\in I}\big(w-(3K/i-B)\big).
\]
For \(I=\{1,3,21\},\{3,7,21\}\), take \((u,v)=((w-3)/9,z/27)\). These coordinates are integral because \(w\equiv3\pmod9\), and two factors in \(s^2\) are multiples of 3, so \(3\mid s\). In the other two cases take \((u,v)=(w,z)\). Expanding gives minimal equations \(v^2=u^3+A_2u^2+A_4u+A_6\) with the following complete integral abscissas. The last column restricts them to the indicated affine function of positive integral \(H\).

| \(I\) | Cremona label | \((A_2,A_4,A_6)\) | \(u\) | All integral abscissas | Possible \(H\) |
|---|---|---|---|---|---|
| 1,3,7 | 4032bc2 | \((0,-804,-7040)\) | \(84H-31\) | −22, −18, −10, 32, 53, 140 | 1 |
| 1,3,21 | 6720z2 | \((1,-105,-297)\) | \(28H-10\) | −9, −7, −3, 11, 18, 51 | 1 |
| 1,7,21 | 141120ds2 | \((0,-53508,-4587968)\) | \(588H-175\) | −154, −139, −126, −118, −112, 266, 336, 413, 476, 1022, 1346, 2534, 7469, 59136 | 1, 13 |
| 3,7,21 | 9408bg2 | \((1,-457,-2185)\) | \(196H-26\) | −19, −5, 23, 31, 170 | 1 |

Every surviving row has the requisite three individual squares by the explicit odd coordinates at 1 and 13. This also classifies every \(H\) for which *any* three-factor product is a square. [Cremona integral-point data below conductor 10,000](https://raw.githubusercontent.com/JohnCremona/ecdata/master/intpts/intpts.00000-09999) · [Cremona integral-point data for conductors 140,000–149,999](https://raw.githubusercontent.com/JohnCremona/ecdata/master/intpts/intpts.140000-149999) · [Definition of XLIST in the published data](https://raw.githubusercontent.com/JohnCremona/ecdata/master/docs/file-format.txt) · [Rigorous computation and cross-check](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q)

### Which subsets actually occur?

**PROVED.** Exactly 13 of the 16 subsets of \(\{1,3,7,21\}\) occur as \(\{i:iH\in\mathcal D\}\). Every subset of size at most two occurs at infinitely many positive odd starts. The only larger subsets occur at the two individual starts above.

For a desired pair \(i<j\), start with odd \(x,y\) at \(H=1\) satisfying \(x^2=4iH-3\), \(y^2=4jH-3\). Their invariant is \(jx^2-iy^2=3(i-j)\). Choose positive \(a,b\) with \(a^2-ijb^2=1\). For \(ij=3,7,21,63,147\) one can take \((a,b)=(2,1),(8,3),(55,12),(8,1),(97,8)\), respectively. The update
\[
 (x,y)\longmapsto (a x+ib y,\; jb x+a y)
\]
preserves the invariant and oddness and increases both coordinates. Also \((ax+iby)^2\equiv a^2x^2\equiv x^2\pmod i\), so \((x'^2+3)/(4i)\) is integral, and odd since \(x'^2+3\equiv 4\pmod8\). The preserved invariant gives \(y'^2=4jH'-3\). Repetition gives arbitrarily large starts with the chosen pair. Above 13 the classification guarantees exactly that pair.

For a singleton use modulus 19. In order \(i=1,3,7,21\) take pairs \((h,r)=(2,9),(4,8),(14,3),(6,8)\). In each case \(r^2\equiv4ih-3\pmod{19}\), and \(4jh-3\) is a nonsquare modulo 19 for the other three \(j\). Let \(x_0\) be the odd coordinate of \(i\) at \(H=1\). By CRT there are arbitrarily large \(x\equiv x_0\pmod{4i}\) with \(x\equiv r\pmod{19}\). Then \(H=(x^2+3)/(4i)\) is a positive odd integer, \(H\equiv h\pmod{19}\), and only \(iH\) lies in \(\mathcal D\). For the empty set take any positive odd \(H\equiv9\pmod{19}\), where all four residues are nonsquares.

## The individual directions

**PROVED.** Every positive odd solution of \(D(y)=3D(x)\) comes from \((1,3)\) by iterating
\[
 (x,y)\longmapsto(2x+y,3x+2y).
\]
The first pairs are \((1,3),(5,9),(19,33),(71,123)\). Indeed \(y^2-3x^2=6\). The inverse step \((2x-y,2y-3x)\) preserves the equation and oddness and decreases the positive first coordinate whenever \(x\ge3\), since \(3x^2+6<4x^2\) there. The second coordinate stays positive since \(y>\sqrt3\,x\). At \(x=1\) the only positive solution is \(y=3\).

Every positive odd solution of \(D(y)=7D(x)\) comes from one of \((1,5),(3,9),(7,19)\) by iterating
\[
 (x,y)\longmapsto(8x+3y,21x+8y).
\]
Here \(y^2-7x^2=18\). The inverse \((8x-3y,8y-21x)\) has both coordinates positive for \(x^2>162\), decreases \(x\), and preserves oddness. For odd \(1\le x\le 11\) direct substitution gives just the three seeds. Their inverse first coordinates are negative, so the three forward orbits are disjoint. In both classifications the forward recurrences preserve the equations and increase the coordinates.

In particular \(7\mapsto21\) in degree coordinates corresponds to \(5\mapsto9\) in odd-leg coordinates. A single Berggren step increments the leg by two. The discrepancy is exactly \(D(t+2)-3D(t)=-(t-1)^2/2\), so a single step realizes tripling only at the degenerate start. At \(t=15\), \(D=57\). Neither tripling orbit nor septupling orbit contains this coordinate on either side. On the outgoing sides the prospective squares are \(681\) and \(1593\). On the incoming sides the prospective tripling square is \(73\), and 57 is indivisible by 7.

## Prime addresses exclude the multiplication branches

**PROVED.** For \(t\ge3\) odd let \(b=(t^2-1)/2, c=b+1\). The six indices from the tetrahedral-preserving, octahedral-raising edit on \((t,b,c)\) are
\[
   6t\pm1,\qquad 3t^2-4,\;3t^2-2,\;3t^2+2,\;3t^2+4.
\]
All exceed 7. For all six to be prime requires \(t\equiv0\pmod5\) and \(t\equiv0,\pm3\pmod7\). For the first condition, the linear pair rules out \(\pm1\) and the quadratic pairs rule out \(\pm2\) modulo 5. Modulo 7 the linear pair rules out \(\pm1\), and \(3t^2+2\) rules out \(\pm2\). Thus the corresponding degree must be 17 or 27 modulo 35. The local conditions give:

* If \(D(y)=3D(x)\) with \(x\ge3\), the lower sextuple has a composite multiple of 7. Otherwise \(x^2\in\{0,2\}\pmod7\), giving \(y^2=3x^2+6\in\{6,5\}\pmod7\). The upper sextuple has a composite multiple of 5, since \(y\equiv0\pmod5\) would give \(x^2\equiv3\pmod5\).
* At **any** odd-leg row with \(D(y)=7p\), its member \(6c-1=12D(y)-7=7(12p-1)\) is composite for integer \(p\ge1\). This applies even when \(p\notin\mathcal D\).
* None of the integral Moore candidates \(t=3,5,15\) passes the combined prime sieve. At 15 the pairs are \((89,91),(671,673),(677,679)\), with \(91=7\cdot13\), \(671=11\cdot61\), and \(679=7\cdot97\).

## Consequence for Chan–Pak and for Moore graphs

**CITED / OPEN.** For a diameter-two Moore graph of degree \(d>2\), the spectral multiplicity test forces \(t=\sqrt{4d-3}\) to divide 15. The integral rows are \((t,d)=(3,3),(5,7),(15,57)\). The first two have graphs, Petersen and Hoffman–Singleton. Degree 57 remains open. Degree two is exceptional, with irrational \(\sqrt5\) and diameter-two example \(C_5\). The analogous Moore-bound examples in degree two across all diameters are the odd cycles \(C_{2r+1}\). [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) · [Prior ray derivation](../moore_class_paths_and_odd_spectra_20261203/ARITHMETIC.md)

The known Chan–Pak gap 21 has odd-leg coordinate 9. Under this same injective map a putative further gap with coordinate 15 would have to equal 57. A tournament with 57 paths exists. Take a directed triangle followed by the six-site tournament with outgoing bitmasks \((22,60,56,49,32,1)\), bit \(j\) indicating an arc to vertex \(j\) for labels \(0,\ldots,5\). All arcs between the two blocks point forward. Every Hamilton path crosses between the blocks exactly once. The factors have 3 and 19 paths, respectively. Hence if every additional gap had coordinate 15 then there would be no additional gap at all. Proving that assignment for every additional gap therefore entails the full outstanding existence direction in Chan–Pak. The simultaneous-start theorem instead classifies a precise arithmetic coincidence using all three coordinates. [Chan and Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) · [THM-1370, all-order tournament exclusions](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

**FINITE-EXACT replay.** From the repository root run `python3 05-knowledge/results/odd_leg_fifteen_chanpak_20261203/moore_check.py`. It compares both Pell recurrences with every odd lower leg through 100,001, checks all four published integral abscissa sets against their equations and filters them, tests the small-residue sieve, and counts all paths of the explicit 57 witness. Completeness of the integral list comes from the cited table.
