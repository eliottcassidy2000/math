# Hamiltonian probes of the marked six, and 39 paths at the first symmetry jump

**PROVED with finite-exact local inputs.** A swap in the original tournament reads both rotations of the signed Collatz table at 27. The three natural swaps together read the Collatz exit modulo $19\cdot37$. Their least positive arm-change signal is **68**, the sole nonzero hidden byte on the ordinary circulant scan. Independently, the 61 factors of the joint table force a 183-vertex minimum for the action of their order-three subgroups. Its first nontransitive quotient has exactly **39 path orbits** with the prefix decomposition $8(1)+4(3)+2(5)+1(9)$.

Use $H$ for the number of directed Hamiltonian paths. Tournament vertices are labelled and every pair has exactly one orientation. A label used for an observation need not be intrinsic to the unlabelled tournament. We keep the old comparisons and vary the comparisons of one specified new vertex. No pairwise score ranking or tie-breaking is required.

## 1. Why the neutral swap was invisible

In the [gain-100 component](GILBREATH-CHANPAK-100.md), let $Q$ be the old seven-label tournament and $z$ the new vertex beating the set with bit mask $M=21$, namely $\{0,2,4\}$. The [two marked arms](GILBREATH-27-CLOCKS.md) have coordinates
$$
 x=(H(Q)-27)/6\in\{0,1,2\},\qquad b=[1\to3].
$$
They are exchanged by the label swap $(1\ 3)$. At $x=1$ these two labels have identical comparisons with every vertex outside the pair, including $z$. Reversing just their mutual arc is the neutral step. Counts are unaffected by any exterior transitive padding.

**Stronger invisibility.** Replace every vertex by an arbitrary nonempty tournament, retaining all cross comparisons uniformly. Even if different replacements are used on 1 and 3, the resulting Hamiltonian counts at the two central states are equal. Indeed the pair forms a module and its replacement is the order join $A\to B$ or $B\to A$. The path-colour polynomial of either join is the same product by [THM-3181, order joins](../../../01-canon/theorems/THM-3181-tournament-half-grid-reciprocity-and-repeated-join-recurrence.md). Its coefficients in the falling-factorial basis give identical path-cover profiles. Substituting this module into the rest of the tournament therefore gives the same count by [THM-3121, quotient walks](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md). The same obstruction holds after adjoining outside labels that treat the pair uniformly. One must break the module or read more than these counts.

## 2. Rewire just one win of the original mark

Put $h_m=H(Q+z_m)$ with $z_m$ beating exactly the bits of $m$. In $M$ replace one of $4,2,0$ by 1, obtaining masks $7,19,22$ respectively. For the same replacement by 3 the masks are $13,25,28$. These pairs exhaust single-win substitutions of this kind. Each new mark keeps its outdegree. Define $D_m=h_m-h_{m\mathbin{\mathrm{xor}}10}$ for the three masks. These are also differences of gains because the common old count cancels. The probe boards themselves can leave the fixed-gain component.

**FINITE-EXACT.** The comparison data on the arm $b=0$ give

| $H(Q)$ | $h_7,h_{13}$ | $h_{19},h_{25}$ | $h_{22},h_{28}$ | $(D_7,D_{19},D_{22})$ |
|---:|---|---|---|---|
| 27 | 51, 93 | 83, 129 | 139, 185 | $(-42,-46,-46)$ |
| 33 | 65, 99 | 105, 137 | 177, 211 | $(-34,-32,-34)$ |
| 39 | 79, 105 | 177, 193 | 209, 231 | $(-26,-16,-22)$ |

On the other arm exchange the entries in every pair. The [checker](chanpak_sixty_one.py) uses the old labelled graph and counts by deletion of the first vertex of a path. Equivalently the three columns are $(-1)^b$ times
$$
 -42+8x,\qquad -46+14x+x(x-1),\qquad -46+12x.
$$

**The primitive arm change.** The integral response matrix has Smith form $\operatorname{diag}(2,2,68)$. Its entry gcd is 2, the gcd of two-row minors is 4, and its absolute determinant is 272. The middle column alone has nonzero second difference. Thus any integral combination constant along each arm must omit that column and cancel the slopes 8 and 12. All such readings are integer multiples of
$$
 A=2D_{22}-3D_7=34(-1)^b .
$$
The smallest positive change across the neutral edge under this constraint is **68**. This conclusion uses integral linear combinations of the specified three differences. Unrestricted rational rescaling would remove the minimum.

Use the $b=0$ arm as the reference and encode the **absolute integer change** $|A-34|$ as an eight-bit word, bit zero first. The only possibilities are 0 and $68=2^2+2^6$. These are exactly the two words with zero line readings on the [circulant board](PALETTE-8-KNIGHT.md#the-board-that-records-a-frobenius-orbit). Every closed knight tour has 32 edges that restore the arm bit. The subtraction is before binary encoding. XOR of the two signed values in a chosen machine representation is a different operation. The equality of 34 with the [shortest excursion bound](GILBREATH-CHANPAK-100.md#shortest-walks-pay-more) uses two distinct optimizations.

## 3. The two exit primes and the cubic rotation

Write $e=27+6x+18b=3+6j$, so $j=4+x+3b$. Normalize the odd Collatz exit as in the [six-state theorem](GILBREATH-27-CLOCKS.md):
$$
 B_j=(Y_e-2)/(9\cdot78557)=27^j.
$$

**At 27.** The middle comparison alone gives
$$
 d=5D_{19}\equiv 5^j\pmod 9,\qquad
 d^2\equiv 7^j,\quad d^3\equiv(-1)^j\pmod9 .
$$
Indeed its three readings after multiplication are $4,2,1$ on the first arm and their negatives on the other. Thus the actual [signed conjugacy](COLLATZ-27-ODD.md) is $J=-C$, with $C$ fixing units modulo 27, multiplying the valuation-one layer by $d^2$, and the multiples of 9 by $d^3$. One nonzero unit modulo nine encodes all six choices. Reading the same comparison modulo three would merge the three positions of each sign.

**At 19 and 37.** The joint formula is
$$
 \boxed{B_j\equiv D_7/2+13D_{19}-74D_{22}\pmod{703}} .
$$
For $b=0$, the three residues of $27^{4+x}$ are $-27,-26,1$ since $27^2-27+1=703$. Their interpolant is $-27+x+13x(x-1)$. The right side minus this polynomial is exactly $703(4-x)$. Both sides negate upon changing arms. In particular **13 is forced by the second difference** $26$ of the target divided by the second difference $2$ of the middle probe. The determinant is invertible at both primes. Among linear combinations of these three probes the coefficients are therefore unique. All three are necessary at 19 and only the first two at 37. An added constant cannot help because the opposite arm negates both target and inputs.

**FINITE-EXACT sharpness outside the three probes.** Among the $\binom{128}{2}$ unordered pairs of masks on the old block, only $(19,25)$ and $(34,40)$ give a difference equal to a fixed unit times $5^j$ mod 9 on every state. In fact $h_{34}-h_{40}=5^j\bmod9$. No single mask gives such a unit multiple, and no pair gives a unit multiple of the inverse clock $2^j\bmod9$. No one difference gives a unit multiple of $8^{\pm j}\bmod19$ or $27^{\pm j}\bmod37$. This test concerns linear clock calibration without an offset. A nonlinear lookup can already distinguish the six states from other observations.

## 4. From the 61 factors to minimal tournament actions

For the signed Collatz table at $27\cdot19\cdot37$ compose with negation to obtain the group $C_6\times S_3^{60}$ from the [joint factor calculation](COLLATZ-27-ODD.md#the-exact-product-at-every-precision). Its order-three rotations give $E=(C_3)^{61}$. They act concretely on ternary lifts. In each active reduced cycle choose one fiber of three lifts, including the nonzero valuation-one cycle at the pure 27 coordinate. The separate order-two action above zero is omitted. The full even-order group cannot act faithfully by tournament automorphisms, because a nonidentity involution would exchange some two vertices and reverse their mutual arc. The odd order-three subgroup is the group used below. Restricting to conjugacies that are odd functions instead gives rank 32 for this subgroup, since the odd-map group has structure $C_6\times S_3^{31}\times C_2$.

**PROVED.** For $E=(C_3)^r$ acting faithfully by automorphisms of a tournament the least order is $3r$. At equality every such tournament is a substitution $T=Q[C_3,\ldots,C_3]$ on $r$ blocks. In particular $r=61$ costs 183 vertices, or 96 at rank 32.

To see this, write each orbit size as $3^{d_i}$. Since $E$ is abelian, the stabilizer of one vertex is the kernel on that orbit, of codimension $d_i$. Faithfulness gives $\sum d_i\ge r$. The inequality $3^{d_i}\ge3d_i$ is strict except at $d_i=1$. At equality the rotations on the triples are independent by dimension. Each triple must be cyclic and every pair of blocks has uniform comparison. Conversely arbitrary such substitutions have the required rotations.

**The beginning of the Chan–Pak spectrum at this minimum order.** For $r\ge4$ the first three possible values of
$$
 R(Q)=H(Q[C_3,\ldots,C_3])/3^r
$$
are $1,117,2977$. The division is exact since rotations act freely on ordered paths. The first value requires a transitive quotient. The next two require respectively a single strong three- or four-vertex component, with all other vertices singletons.

Indeed, by [THM-002, odd-cycle collections](../../../01-canon/theorems/THM-002-ocf.md), restricting to an induced subquotient cannot increase $R$. Keep its collections and allow independent internal triangles on omitted blocks. An extra mixed triangle involving any omitted block makes the inequality strict. This uses the mechanism of [THM-5094, orbit-profile costs](../../../01-canon/theorems/THM-5094-cyclic-orbit-profile-cost-and-sharp-sevenfold-path-floor.md). A strong quotient of size at least four contains a strong four-set. Take a directed triangle and a vertex with mixed incidences to it. If none exists, its dominators and dominated vertices must both be present, with some edge from the latter to the former by strong connectivity. Use that edge and two triangle vertices. Every vertex of a nontrivial strong component belongs to a triangle, since otherwise its in-neighbors all dominate its out-neighbors, contradicting strong connectivity. These facts give strictness for larger components.

The sole strong four-type has outmasks $(8,1,3,6)$ up to relabelling, as can also be seen by adjoining a mixed fourth vertex to a triangle. The ordered cover weights of a cyclic triple for one, two, three runs are $3,6,6$. Summing over directed quotient walks visiting each label between one and three times gives normalized totals 117 and 2977 for the triangle and the strong four-type, respectively, by the [quotient kernel](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md). This is a finite-exact recurrence with one current vertex and one visit counter per label. Counts multiply along ordered components and $117^2>2977$. The already known [nine-site ring count](../collatz27_field_ring_folded_tournament_recursions_20261205/README.md) is $3159=27\cdot117$.

## 5. The prefix weights inside the 117

In the first nontransitive case, rotate the three cyclic quotient blocks as well as their three individual triangles. This extra rotation exists in the tournament after forgetting the individual names of the three factors. It need not be a symmetry of the labelled Collatz table. The free path action now gives $117/3=39$ orbits. Transitive padding by other triple blocks contributes no new choices modulo their own rotations.

In the nine-vertex component, a run is a maximal contiguous piece in one block. Normalize the starting block by quotient rotation. The run word must cycle through the three blocks in order. A block appearing once has one choice up to internal rotation. For two appearances the bit is whether its first run has length 1 or 2. For three appearances the bit is the direction of its three singletons relative to the cyclic orientation. These choices are independent because cross comparisons are uniform.

| total runs | visits in starting order | path orbits |
|---:|---|---:|
| 3 | 111 | 1 |
| 4 | 211 | 2 |
| 5 | 221 | 4 |
| 6 | 222 | 8 |
| 7 | 322 | 8 |
| 8 | 332 | 8 |
| 9 | 333 | 8 |

Pair lengths $3+\ell$ and $9-\ell$ for $0\le\ell<3$. Each has exactly $\ell$ two-visit blocks. Read those split bits first, in starting order for the shorter length and reverse order for the longer. The shorter case stops at that prefix. The longer has $3-\ell$ three-visit orientation bits left, in reverse block order, completing a leaf. Length six gives just a leaf with three split bits. The code is invertible up to the specified rotations. Hence each proper prefix has one unextended case and one case for each descendant leaf. This realizes the [prefix-incidence flag](../square_knot_rh_bit_eighth_wedge_39_20261209.md#4-the-39-flag-and-the-square-root-of-two-half-step)
$$
 39=8(1)+4(3)+2(5)+1(9)=15+24 .
$$
The binary words here are path data. This does not identify path orbits with a canonical basis of the rank-39 line space.

## 6. A general low-bit law for substitutions

**PROVED.** Let $Q$ be any tournament, $T=Q[A_i]$ with nonempty blocks, and $R=H(T)/\prod_i H(A_i)$ interpreted modulo powers of two by inverting the odd denominators. Let $c_i$ count all simple directed cycles of $Q$ containing $i$, with cycles taken up to cyclic rotation and **both even and odd lengths included**. Then
$$
 R\equiv1+2\sum_{|A_i|=1}c_i\pmod4 .
$$
In particular the entire normalized minimal-action spectrum above is $1\bmod4$. For two substitutions of equal respective block sizes, with $\eta_i$ the parity of Hamiltonian cycles on $A_i$ if its size is odd and zero otherwise, one further bit obeys
$$
 R-R'\equiv4\sum_i c_i(\eta_i-\eta_i')\pmod8 .
$$
A directed cycle has length at least three throughout.

For the proof let $p_i(s)$ count unordered spanning path covers of $A_i$ by $s$ paths. Each quotient walk with visit multiplicities $s_i\ge1$ contributes a product of local factors $s_i!p_i(s_i)/H(A_i)$. For one visit this is one. For two visits on size $n\ge2$, $p_i(2)$ is odd, by summing products of odd path counts over the $2^{n-1}-1$ bipartitions. A single tripled letter with every other letter occurring once gives an even number of walks, by exchanging the two nonempty excursions between visits. A single doubled letter at $i$ gives $c_i$ walks modulo two. Indeed its excursion traces a cycle through $i$. Contracting it to that vertex leaves a Hamiltonian path on the rest together with $i$, with an odd number of choices. Four visits already supply a factor of eight.

Thus modulo four one obtains $H(Q)+2\sum_{|A_i|\ge2}c_i$. By the odd-cycle formula $H(Q)=1+2\sum_i c_i\bmod4$, since each odd cycle is then counted an odd number of times. This proves the first claim.

For the next bit, on size $n\ge3$ the two-visit factor is $6+4\eta_i\bmod8$. To see it, let $o_i$ count odd cycles in that block. In $p_i(2)$ each odd cycle on $d$ labels is contained in one part in $2^{n-d}-1$ bipartitions. Expand the two Hamilton counts modulo four to obtain $p_i(2)=2^{n-1}-1+2(o_i-\eta_i)\bmod4$. Divide twice this expression by $1+2o_i\bmod4$, giving the displayed factor. For sizes below three both blocks have identical profiles. The three-visit factor is fixed modulo four by block size, since $p_i(3)$ is congruent to the number of set partitions into three nonempty parts modulo two. In the difference of normalized counts, a changed factor is therefore divisible by four, two repeated letters give zero modulo eight, and a single tripled letter cancels by the excursion exchange. Only the single doubled letter remains, proving the formula.

## Scope and replay

Run **python3 -B chanpak_sixty_one.py** here. The [checker](chanpak_sixty_one.py) tests all 128 masks and their pairs, enumerates the 3,159 physical paths and the 39 prefix classes, evaluates both normalized jumps and tests the low-bit formulas on the listed quotient samples. The fixed-gain graph specifies which labelled comparison is missing. This construction supplies no time coordinate or sibling-height bound for a moving Gilbreath winner. In particular it does not convert the logarithmic gap mismatch count to a path charge.
