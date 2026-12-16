# One fringe prime suffices for the optimal reflected Gilbreath shelf

Take the [exact height-14 reflected flag lift](https://github.com/eliottcassidy2000/math/blob/7fbfc709a50e760df804135996682b636b6af63e/research/heraclitus_gilbreath_exact_reflected_flag_minimum_height_fourteen_20261216.md). At reverse depth \(t\), affine half-gap repair \(B+\lambda g_i\) uses the least admissible dilation \(\lambda=3,21,3,15,3,3,15,15\) by phase \(t\bmod8\), as in the [primorial obstruction](https://github.com/eliottcassidy2000/math/blob/0617670cb2d0f8b8201b5cb376bd5be9ddc78c52/research/gilbreath-height-fourteen-reflected-primorial-shelf-obstruction.md). Write \(L=t-6\), the number of plateau vertices, and \(P_t=\prod_{3\le p\le L}p\). The [previous padding argument](https://github.com/eliottcassidy2000/math/blob/b7e8e190aace7f3f1a26a168fe691c6c334a8262/research/gilbreath-reflected-plateau-exact-padding-via-six-offset-wheel.md) got \(P_t\le B_{\min}\le49P_t\) by ensuring one chosen hole survives.

**Sharper exact test.** For \(t\ge2050\), only the first odd integer strictly above \(L\) can obstruct already-primorial padding. If it is composite, \(B_{\min}=P_t\). If it is prime \(p\), the exact remaining exclusions on \(B\) are a short list of rational residues modulo \(p\) below. In particular \(B_{\min}\le10P_t\), and in odd depth phases the worst bound is \(5P_t\). This is an admissibility calculation, not realization by consecutive primes.

## Require every hole to be filled, not one named hole

Given \(p=L+j\), \(1\le j\le12\), and \(p\nmid B\), normalize the plateau by translation and division by \(2B\), so that it fills \(0,\ldots,L-1\). For a left fringe vertex let its index relative to the plateau start be \(i\in\{-8,\ldots,-1\}\); for a right fringe vertex write that index as \(L+r\), \(r\in\{0,1,2,3\}\). Let \(g\) be the nonzero unpadded partial-sum offset of the vertex from the plateau. To fill hole \(L+k\), \(0\le k<j\), the normalized ratio \(B/\lambda\) must be one of these residues:
\[
 \frac{g}{k-j-i}\quad\text{for a left vertex},\qquad
 \frac{g}{k-r}\quad\text{for a right vertex}.
\]
Omit denominator zero. For large \(p\), such an address cannot fill the hole, since \(g\ne0\) is a unit. Filling **all** holes is equivalent to taking the intersection of these rational lists reduced modulo \(p\). Every numerator has absolute value at most 85, every nonzero denominator at most 12. For \(p>2040\) two different fractions cannot collide: their nonzero cross difference has size at most \(2\cdot85\cdot12\). Therefore perform the intersection over the rationals once, independent of \(p\).

The computation gives an empty rational intersection for \(j\ge4\); at \(j=3\) the sole surviving phase is 7, in which \(L+3\) is even. At \(j=1,2\) only the one consistent with an odd \(p\) can occur. The exact relevant lists, for \(B/\lambda\bmod p\), are:

| Phase | \(j\) | Forbidden rational residues | Bound for \(B_{\min}/P_t\) |
|---|---:|---|---:|
| 0 | 1 | \(-55/7,-55/6,-53/5,-12,-14,-18,-10,-22/3\) | 9 |
| 1 | 2 | \(-28\) | 2 |
| 2 | 1 | \(-40/7,-13/2,-37/5,-17/2,-28/3,-7,-14,-18,-11\) | 10 |
| 3 | 2 | \(-26/3,-21,-12,-9\) | 5 |
| 4 | 1 | \(-9,-59/6,-11,-25/2,-14,-18,-10,-22/3\) | 9 |
| 5 | 2 | \(-16,-28,-12\) | 4 |
| 6 | 1 | \(-46/7,-15/2,-43/5,-9,-28/3,-7,-14,-18,-11\) | 10 |
| 7 | 2 | \(-21,-9\) | 3 |

To replay the finite arithmetic, take the first eight raw gaps of each phase (three boundary values and five fixed padding columns) and their running sums \(G_i\), giving the left offsets \(G_i-G_8\) for \(i=0,\ldots,7\). Take the four moving-strip values from the same cap-14 formula in their spatial order, and their positive running sums for the right offsets. In each list above form the fractions for \(k=0,\ldots,j-1\) and intersect after reduction to lowest terms. For \(j=3\) the phase-7 leftover is \(-9\). A separate modular replay compared every nonzero \(B\bmod p\) at 116 fringe primes over depths 2108–2189, totaling 248,214 prime/depth/padding checks, with these intersections.

The \(p\mid B\) case never obstructs for these fringe primes: the plateau collapses to one residue and there are only twelve outside vertices. For the trial multipliers \(B=P_tu\), the first \(1+\#\{\text{forbidden fractions}\}\) positive \(u\)'s are all distinct modulo \(p\), and \(P_t/\lambda\) is invertible there. This proves the bounds and gives the exact least multiplier by a one-prime lookup. Primes through \(L\) were taken care of by the phase dilation, and primes above \(L+12\) cannot obstruct by cardinality. Nothing here removes the primorial lower bound or shows that the prime tape admits an affine repair.

## The first three trial multipliers already suffice

The previous bound used only the number of forbidden fractions. The lists give a stricter result by keeping the **same initial residue** through the trials. Put \(x=P_t/\lambda\bmod p\), and let \(S\) be the listed rational set for the phase. Trial \(u\) fails iff \(ux\) is a reduction of an element of \(S\). If \(u=1\) fails, let \(r\in S\) be its unique rational representative. For \(u=2,3\), the test is exactly \(ur\in S\) over the **rationals**: for all pairs drawn from each displayed list and \(1\le u\le3\), the largest possible absolute cross difference \(|u n_1d_2-n_2d_1|\) is 838. So no extra equalities occur modulo the tested prime \(p>2040\).

Checking the lists, the only \(r\in S\) with \(2r\in S\) are:
- phase 2: \(-7\);
- phase 4: \(-9\);
- phase 6: \(-9,-7\).

None also has \(3r\in S\). Thus the **exact worst-case factor from the lists is 3**, not 10: \(P_t\le B_{\min}\le3P_t\) for all \(t\ge2050\). In the five remaining phases it is at most \(2P_t\). More precisely, the optimal multiplier is 1 if the exceptional prime is absent or \(x\notin S\); it is 3 in the four phase/residue cases just listed, and otherwise it is 2. The exceptional prime was already unique. The value 3 is sharp as a test with the residue \(x\) allowed to vary freely; whether the actual primorial residue realizes all of those cases is a separate question.

Finite primorial check: for each prime (2050≤ p<100000), test both compatible depths (t=p+4,p+5) with the running primorial evaluated *before* multiplying by (p). Across 18,566 depth/prime pairs the least multiplier was 1 in 18,563 and 2 in 3; none needed 3. An actual multiplier-2 case is (t=3636,p=3631), phase 4: (P_t≡3589) and (λ=3), so (P_t/λ≡-14 mod 3631), while (-28) is not forbidden. Thus the multiplier cannot be uniformly reduced to 1 for actual primorials. The finite check does not exclude a later multiplier-3 case.
