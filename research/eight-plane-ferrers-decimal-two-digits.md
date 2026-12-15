# Two decimal intersection digits and one comparison recover the twelve-slot histogram

**PROVED in the marked splitting-line family.** Supply the three oriented endpoint bits. To recover all four counts of zero placements it suffices to take the last decimal digits of two signed integral intersection readings and one comparison against ten. With the two digits alone some counts always collide, despite having 100 possible outputs for at most 84 inputs. Even an extra affine parity bit on the three carries cannot repair every collision. The comparison can.

## Which readings are available

Use the [marked splitting-line construction](eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) and its [four placements per free zero orbit](eight-plane-ferrers-node-count-parity-and-line-bank-index.md). Number the nonidentity elements of the relative sign group by $0,1,2$. The numbers of moves of the three types are
$$
 k_i=2q_i+b_i,\qquad b_i\in\{0,1\},\qquad
 q=(x,y,z)\in S_s=\{q\in\mathbb Z_{\ge0}^3:\ \textstyle\sum_i q_i\le s\},
 \qquad s=\left\lfloor\frac{12-\sum_i b_i}{2}\right\rfloor.
$$
The identity count is $12-\sum_i k_i$. Fix the canonical lift $T^+$, with $T^+\cdot H=1$ and $T^+\cdot C_i^+=1-b_i$. Relative endpoint bits plus move parity also supply $b$. Every point of $S_s$ occurs for the fixed $b$, since the twelve placements are independent. This includes unguarded words, in contrast with the [377 guarded supports and their dyadic widths](zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md).

By the [integral half-glue formula](eight-plane-determinant-ferrers-guarded-carry-intersections.md), set
$$
 a_{ij}=T^+\cdot(U_{ij}-H)=q_i+q_j.
$$
A digit below means the least nonnegative residue modulo ten of a **fixed signed integer combination** of these three readings, allowing constants. This includes all three plus coordinates and all four mixed exceptional totals as extra terms at fixed $b$, since $2q_i=a_{ij}+a_{i\ell}-a_{j\ell}$. The lower bounds concern this specified bank. We also consider a separate version where the second form may depend on the first digit.

The source is the labelled list of placements. The recovered object is its histogram. Neither the order of the placements nor the zero names within one bin can be recovered this way. The intersection statements concern marked deformations and the transported numerical tests. They do not assert effectivity of the probes on the pinned surface.

## A decoder using a different intersection for the carry

For every $s\le6$ take
$$
 P=a_{02}\bmod 10,\qquad Q=(2a_{01}+a_{02}-a_{12})\bmod 10,\qquad
 D=\mathbf1[4a_{12}-a_{01}\ge10].
$$
Thus $P=x+z$ exactly, $Q=(3x+y)\bmod10$, and the comparison is on $h=-x+3y+4z$, the pairing with $4U_{12}-U_{01}-3H$. For $0\le x\le P$, put $z=P-x$ and $y=(Q-3x)\bmod10$. Keep only $y\le s-P$ and compare $h$ with ten. There is exactly one surviving triple for each actual report.

To see why, an equal-digit pair in increasing $x$ has difference $(d,e,-d)$ with $1\le d\le P$, $|e|\le6-P$ and $3d+e\equiv0\bmod10$. The four possibilities are in the table. For each row the first triple has $z\ge d$, $y\ge\max(0,-e)$ and $x+y+z\le 6-\max(0,e)$. These bounds give the intervals shown, using $h'-h=3e-5d$.

| $d$ | $e$ | $h$ | $h'$ |
|---:|---:|---:|---:|
| 1 | $-3$ | $[11,21]$ | $[-3,7]$ |
| 2 | 4 | 8 | 10 |
| 3 | 1 | $[10,20]$ | $[-2,8]$ |
| 4 | $-2$ | 22 | $-4$ |

Every pair straddles the threshold. Every row also needs $s\ge4$, since $d+|e|\le s$. Thus $P,Q$ suffice alone through $s=3$. The carry of $3x+y$ itself fails already on $(0,3,1)$ and $(1,0,0)$, since both even give the same full pair $(1,3)$. The other intersection supplies the missing comparison.

## Sharp lower bounds by the two primes in ten

**PROVED.** On the integer simplices $S_s$ the following existence bounds are exact.

| Allowed report | Largest $s$ for recovery of every point |
|---|---:|
| Two digits | 3 |
| Two digits and an arbitrary extra bit | 6 |

At $s=6$ no affine binary function of $q\bmod2$ works as the extra bit. The obstruction at $s=7$ concerns a symbolic larger simplex. In the actual twelve-slot family $s=4,5,6$, so the two digits alone fail for **every** fixed endpoint profile.

Write $v=(x,y,z,s-x-y-z)$, with the slack as a fourth coordinate. Differences have sum zero. Modulo two, every digit form on differences kills $1111$. Modulo five the kernel of the two forms contains a line in the three-dimensional sum-zero space. Fix any such line with generator $w$. Two points collide whenever
$$
 v'-v\bmod 2\in\{0000,1111\},\qquad v'-v\bmod5\in\langle w\rangle.
$$
This is sufficient even if either kernel is larger. Permuting the four coordinates preserves the first condition. Up to permutation and rescaling there are just five types of $w$. With two zeros the other entries are opposite. With one zero two nonzero entries must agree, since three distinct elements of $\mathbb F_5^\times$ have nonzero sum. Without zeros the multiplicities are $3+1$, $2+2$ or all distinct. In the remaining putative case $1,1,a,b$ with distinct $a,b\in\{2,3,4\}$, their sum would require $a+b=3$ in the field, which is impossible.

The entries of each exhibited pair or triple are four-coordinate words. Each group has common sum, which can be raised by adding equal slack to every member. In the second column the sums are at most four. In the third the two words agree coordinatewise modulo two and have sum at most six. The last column has sum at most seven. Each group satisfies both sufficient collision conditions by subtraction.

| $w$ | Pair by 4 | Pair defeating any parity by 6 | Triple by 7 |
|---|---|---|---|
| 0014 | 0002, 0020 | 0002, 0020 | 0004, 0022, 0040 |
| 0113 | 0004, 0220 | 0004, 0220 | 0114, 0330, 5001 |
| 1112 | 0003, 1110 | 0006, 2220 | 0006, 1113, 2220 |
| 1144 | 0011, 1100 | 0022, 2200 | 0022, 1111, 2200 |
| 1234 | 0013, 3100 | 0042, 2400 | 0043, 2401, 3130 |

Thus the only possible five-kernel type for a successful two-digit and one-bit report at $s=6$ is the all-distinct type. The displayed decoder uses exactly that type, since its generator in slack coordinates is $(1,2,4,3)$ modulo five. Both digits together have kernel exactly $\langle1111\rangle$ modulo two. In particular, all six all-distinct projective lines work after permuting slack coordinates. Such a permutation sends each pair sum to a pair sum or its complement in $s$.

## An adaptive second digit works on seven of the eight sign profiles

**PROVED.** Allow the second signed combination to depend on the first digit. Then two digits suffice precisely for $s\le5$. Applied at twelve slots, the obstruction occurs only when $b=000$, the canonical all-plus profile.

For the construction set
$$
 A=(2a_{01}+a_{02})\bmod10,\quad
 B=\begin{cases}
 (2a_{02}-a_{12})\bmod10&4\le A\le7,\\
 (2a_{02}+a_{12})\bmod10&\text{otherwise}.
 \end{cases}
$$
On $S_5$ the sorted second digits for $A=0,1,\ldots,9$ are
$$
 015689,\ 23679,\ 01678,\ 12489,\ 13478,\ 012459,\ 023457,\ 013568,\ 024579,\ 035678.
$$
This finite table follows by substituting $0\le x\le5,\ 0\le y\le5-x,\ 0\le z\le5-x-y$ in the two formulas. Each row is repetition-free and the lengths sum to 56. Given $A$, the legal second digit is therefore reversible.

For the obstruction take $s=6$ and use just the 24 slack words of sum six whose four coordinates have the **same parity**. These come from doubling 20 compositions of three, or adding $1111$ to the four doubled compositions of one. Every pair sum is even. Each digit can therefore give at most five distinct values, fully distinguished by its residue modulo five.

Up to an affine change of output and permutation of slack coordinates, the first mod-five form has one of the following coefficient quadruples. Adding a constant to every coefficient only translates the output. For the multiplicity pattern $2+1+1$ normalize the repeated value to zero and one single value to one. The remaining single value is 2, 3 or 4, and interchanging the singles identifies 2 with 3. Four distinct values can be translated to $0,1,2,3$. The other multiplicities give the first three rows.

| Coefficients | Counts at residues 0 through 4 on the 24 words |
|---|---|
| 0000 | 24, 0, 0, 0, 0 |
| 0010 | 10, 4, 6, 1, 3 |
| 0110 | 4, 4, 8, 0, 8 |
| 0120 | 6, 3, 5, 5, 5 |
| 0140 | 8, 3, 5, 5, 3 |
| 1230 | 5, 5, 5, 5, 4 |

All but the last have a fiber too large for the second digit. For the last, the zero fiber projects onto
$$
      (0,0),\ (0,2),\ (1,3),\ (2,4),\ (4,0)
$$
in the first two coordinates over $\mathbb F_5$. The other two coordinates there are affine functions of these two by the sum and first-digit equations. Every possible second digit on this fiber therefore reduces to an affine form in the plane. The chords from the origin have slopes $\infty,3,2,0$. The chord from $(0,2)$ to $(1,3)$ adds slope 1, and that from $(1,3)$ to $(4,0)$ adds slope 4. All six possible kernel directions occur. Every second linear form therefore identifies a pair even after it learns the first digit.

## Size of the comparison

**FINITE-EXACT.** At $s=6$ the pair $P,Q$ has 40 singleton and 22 doubleton fibers. Among all pairs of digits, the least coefficient sum $|u|+|v|+|w|$ for a successful third comparison
$$
             u a_{01}+v a_{02}+w a_{12}\ \ge t
$$
is **five**, allowing any threshold $t$. For the lower bound one need only check the displayed pair. Indeed any qualifying pair must have an all-distinct line in its kernel. Permute to the decoder's line. The resulting collisions include every collision of $P,Q$ by the two-prime criterion, and permutation preserves the coefficient sum up to a change of constant. For each coefficient vector the 22 pairs require $t$ to be strictly greater than the largest of the smaller values and at most the least of the larger ones. No vector of coefficient sum below five admits such $t$. The comparison $(-1,0,4)$ allows both nine and ten.

## How often must a third query be requested?

**FINITE-EXACT.** Give each of the $4^{12}$ labelled placement words equal weight. Supply $b$ first. The first digit may depend on $b$, the second on $b$ and the first digit, and the decision to request another reading on everything seen so far. Require exact recovery on every input. Then the least possible number of words needing a third query is
$$
          \boxed{30{,}826\ \text{of}\ 16{,}777{,}216}
              \qquad\text{(about $0.184\%$).}
$$
One comparison of a **single** half-glue intersection suffices for all the third queries. This is a different cost from minimizing the coefficient sum of a comparison after two fixed digits.

Use the preceding $S_5$ code whenever $b\ne000$. On the remaining profile use
$$
 A=(x+2y+3z)\bmod10,\qquad
 B=\begin{cases}
 y+5z & A\in\{9,0\},\\
 5y+z & 1\le A\le3,\\
 y-3z & 4\le A\le7,\\
 y-z & A=8
 \end{cases}
 \pmod{10}.
$$
The first form is $a_{02}+2a_{12}$. All four second forms are allowed, since a coefficient triple $(l,m,n)$ on $(x,y,z)$ is an integral combination of pair sums exactly when $l+m+n$ is even. The required weights on $a_{01},a_{02},a_{12}$ are $(l+m-n,l+n-m,m+n-l)/2$.

There are 70 singletons and seven ambiguous pairs on $S_6$. The latter have reports $(0,0),(0,5),(2,0),(4,8),(6,0),(8,4),(8,9)$. On each such report compare $a_{01}\ge3$, equivalently $T^+\cdot U_{01}\ge4$. The two candidates disagree.

For optimality enumerate the 500 coefficient triples modulo ten of even sum. Constants only relabel outputs. For each first form and each of its fibers independently, try all 500 second forms. For every resulting nonsingleton report charge **all** its members $q$, each with weight
$$
      \frac{12!}{(2x)!(2y)!(2z)![2(6-x-y-z)]!}.
$$
They must all request more information because the decision so far is identical. Sum the separate minima over the first fibers, then minimize over the first form. Exactly 48 first forms attain 30,826. This lower bound permits unrestricted later queries. The displayed decoder attains it with one bit. The word weight is essential here because the endpoint profile and the marked histograms both have unequal masses.

Run `python3 -B research/eight-plane-ferrers-decimal-two-digits.py` from the repository root. The [checker](eight-plane-ferrers-decimal-two-digits.py) enumerates all 455 twelve-slot histograms, verifies the five witness types against all 31 projective lines, checks every coefficient vector of sum at most five for the fixed-digit comparison, and optimizes the adaptive query budget. All lower bounds concern the stated linear digit channels. An unrestricted enumeration of 84 items could of course use two decimal digits by indexing them.
