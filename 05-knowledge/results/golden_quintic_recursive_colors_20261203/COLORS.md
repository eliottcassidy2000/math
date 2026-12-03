# A five-cycle inside the canonical ABC recursion

The archived shared dictionary takes \(C\mapsto CA,\ A\mapsto B,\ B\mapsto CA\). Its fixed infinite word begins \(CABCACABCABCACABC\). Keep the original exceptional slots \(A,0,B,C\) when comparing choices of representation. The following calculations use the canonical shared continuation. An older supplied stripe changes its 35th symbol and requires an occurrence-dependent choice. [Canonical shared dictionary](../zeckendorf_target_selection_20261113/history/SHARED_DICTIONARY.md) · [Color-driven Zeckendorf carries](../colored_ferrers_recursion_20261203/WORD.md)

## An integer as a cached instruction

Write \(S_j=\sigma^j(C)\), and \(W[n]\) for the prefix ending at cell \(n\). The lengths of the cached objects \(S_j\) are \(1,2,3,5,8,13,21,34,55,89,\ldots\). For \(j\ge2\), \(S_j=S_{j-1}S_{j-2}\). Thus the objects on the right can be shared across requests. The cache key of a generic expansion is the letter together with its depth. The table lists the incoming cell and the length of each contiguous cached block. Letter populations use order A, B, C.

| Row | Incoming cell | Block lengths | Letter populations | Dangling C | Projective label |
|---:|:---:|---|---|---:|---:|
| 2 | A | 2 | 1,0,1 | 0 | 0 |
| 3 | B | 3 | 1,1,1 | 0 | 1 |
| 5 | A | 5 | 2,1,2 | 0 | 2 |
| 7 | A | 5,2 | 3,1,3 | 0 | ∞ |
| 8 | B | 8 | 3,2,3 | 0 | 3 |
| 9 | C | 8,1 | 3,2,4 | 1 | 3 |
| 15 | A | 13,2 | 6,3,6 | 0 | 2 |
| 112 | A | 89,21,2 | 43,26,43 | 0 | ∞ |
| 113 | B | 89,21,3 | 43,27,43 | 0 | 3 |
| 114 | C | 89,21,3,1 | 43,27,44 | 1 | 3 |

**PROVED.** Catalan's neighboring powers appear as \(W[8]=S_4, W[9]=S_4C\). One refinement sends these objects to \(W[13]=S_5\) and \(W[15]=S_5S_1\). Thus the extra cell of \(3^2=2^3+1\) becomes the entire terminal block of 15. At the other two sides,
\[
 W[112]=S_9 S_6 S_1,\qquad W[113]=S_9 S_6 S_2.
\]
The update reuses all 110 cells in the first two blocks, and one terminal refinement changes \(CA\) to \(CAB\). At 7→8 the same incoming B consumes both 5 and 2. The surviving stack distinguishes the two B instructions. The identities follow either by expanding the displayed pointers or by the archived sibling rule. They use the particular adjacent powers 8 and 9. The uniqueness theorem for consecutive perfect powers is an independent arithmetic result. [Mihăilescu, *Primary Cyclotomic Units and a Proof of Catalan's Conjecture*](https://doi.org/10.1515/crll.2004.048)

## The discriminant prime produces five movable labels

**PROVED.** Compress every complete \(CA\) to the tile \(U\) and every \(B\) to \(V\). Then \(U\mapsto UV, V\mapsto U\). A prefix with populations \((a,b,c)\) consists of \(u=a\) long tiles, \(v=b\) short tiles and a possible dangling \(C\) with \(e=c-a\in\{0,1\}\). Its full color refinement sends
\[
 (u,v,e)\longmapsto (u+v+e,u,0).
\]
On complete tiles, this is the matrix \(Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\) acting on the column \((u,v)\). Its eigenvalues are \(\varphi\) and \(-\varphi^{-1}\). Thus \(\operatorname{tr}Q^2=3,\ \operatorname{tr}Q^4=7\), precisely the field traces of \(\varphi^2,\varphi^4\); \(7=3^2-2\). The characteristic discriminant of \(Q\) is 5.

Reduce modulo 5. The resulting action on \(z=u/v\) is \(z\mapsto1+1/z\). Its double fixed point is \(z=3\). Change coordinate to
\[
 x=\frac{3}{z-3}=\frac{3v}{u-3v}.
\]
In homogeneous coordinates \(u'-3v'=v-2u=3(u-3v)\pmod5\), giving \(x'=x+1\) at every finite \(x\). The fixed point is now \(\infty\). The five movable points form one 5-cycle, and the ordinary powers of the original memoized substitution act by \(x\mapsto x+j\) at refinement depth \(j\). The projective order is exactly 5, whereas \(Q^5=3I\pmod5\) and \(Q\) itself has order 20.

This gives a map on actual colored prefixes. Row 112 has tile counts \((43,26)\) on the fixed line \(u=3v\pmod5\). Its next cell B changes this to \((43,27)\) on movable label 3. Rows 8 and 9 both have label 3. On refinement 8 goes to label 4 at row 13, and 9 goes to label 2 at row 15, because of its dangling C. A second failure occurs at 65, the first row after 1 whose complete tile vector is zero modulo 5, so no projective point exists there. Retaining \((u,v,e)\) preserves the full update, and recording a separate zero symbol suffices to describe the projection's domain.

**Quintic interpretation.** A permutation normalizing the five-cycle \(x\mapsto x+1\) must carry it to some nonidentity power \(x\mapsto x+d\), hence satisfies \(g(x+1)-g(x)=d\). Precisely the twenty maps \(x\mapsto dx+b\) qualify, with \(d\in\mathbb F_5^\times, b\in\mathbb F_5\). In \(\mathrm{PGL}_2(5)\) this is also the full normalizer: every normalizer fixes the unique fixed projective point, and every affine map fixing it normalizes translations. Choosing a quintic root label and one generator of the radical 5-cycle identifies this permutation action with the Galois action of \(D_5(X)-3\) derived in the [quintic calculation](QUINTIC.md). With the indicated labeling its Frobenius multipliers at \(p\ne5\) are \(p(\frac p5)\bmod5\), so at 2,3,7,113 they are 3,2,3,2. The tile matrix constructs a 5-cycle and its normalizer. Arithmetic supplies which affine conjugacy class occurs at a prime. A projective prefix point is a possible root *label*, where defined, and on its own furnishes no Frobenius test.

## What physical length determines about a root label

**PROVED.** For every prefix, \(2u+v=n-e\). For every nonzero tile vector modulo 5, the movable label is 2 exactly when \(n\equiv e\pmod5\). Indeed \(3v=2(u-3v)\) is equivalent to \(2u+v=0\pmod5\). A vector satisfying this equation and \(u-3v=0\pmod5\) would be zero. Thus the common label of 5 and 15 is forced by their complete tiles and their lengths modulo 5. Away from multiples of five, a complete prefix can never carry label 2.

The tile vector \((u,v)\bmod5\) is uniformly distributed over its 25 states as physical row length grows, independently of the dangling flag, whose density of ones is \(\alpha=\varphi^{-2}\). To prove this, restrict to any progression \(n\equiv r\pmod5\). The phase \(\theta=\{(n+1)\alpha/5\}\) is uniformly distributed on the unit circle by irrational rotation. Write \(5\theta=j+s\), with integer \(0\le j<5\) and \(0\le s<1\). The Beatty formulas give \(u\equiv j\pmod5\) and \(e=[s\ge1-\alpha]\). Each \(j\) occupies one fifth of the progression and has the same conditional flag frequencies. For a prescribed triple \((u,v,e)\bmod(5,5,2)\) the admissible progression is precisely \(r=2u+v+e\pmod5\). Averaging over the five progressions gives the claim. Consequently the zero vector occurs with density \(1/25\), each of the six projective directions with density \(4/25\), and the union of the five movable root labels with density \(4/5\). These densities range over all positive integer row lengths.

## When fivefold Fibonacci shifts preserve all three populations

**PROVED.** Put \(\alpha=\varphi^{-2}\) and let \(P(n)=(a(n),b(n),c(n))\). The archived exact prefix formulas give \(a(n)=\lfloor(n+1)\alpha\rfloor\), \(c(n)=\lfloor(n+2)\alpha\rfloor\), and \(b(n)=n-a(n)-c(n)\). For every \(k\ge3\), set \(h=5F_{2k}\). The set of nonnegative \(n\) satisfying \(P(n+h)\equiv P(n)\pmod5\) has natural density
\[
 1-10\varphi^{-2k}.
\]
Meanwhile \(Q^{n+h}=Q^n\) projectively at *every* depth \(n\). Depth and physical prefix length are two different arguments to the cached constructions. [Archived exact prefix counts](../session41_owned_attachments_fibonacci_20261023/COLORED_GRID_AND_PHASE_QUOTIENT.md)

Indeed \(h\alpha=5F_{2k-2}+\delta\), with \(\delta=5\varphi^{-2k}\) by Binet's formula. Since \(0<\delta<\alpha<1/2\), the A count gains \(5F_{2k-2}\) unless \(\{(n+1)\alpha\}\ge 1-\delta\), in which case it gains one extra. The same rule for C uses \(n+2\). The two exceptional intervals are disjoint since their starting phases differ by \(\alpha\). Outside them, B's gain is also a multiple of 5. In either interval at least one count differs modulo 5. Irrational rotation visits each interval with density equal to its length, giving the result. This last statement follows from the geometric-series bound on each nonconstant Fourier average and Weyl's criterion.

For \(h=105=5F_8\) and each \(n=7,8,9\), the exact difference \(P(n+h)-P(n)=(40,25,40)=5(8,5,8)\). This explains why the same three modular population records and the same three successive projective labels occur at 112,113,114. Row 3 is the first positive failure at shift 105: its C count gains 41. On the linear side the projectively invisible shift still has \(Q^{105}=3I\) modulo 5.

Run `python3 colors.py` in this directory. It compares 4,096 prefixes from literal substitution, memoized subtree populations, two Beatty floors, and a colored block stack. It exhausts the projective action over the field and tests the normalizer inside all 120 permutations. It also checks the two boundaries for each of four fivefold Fibonacci shifts.
