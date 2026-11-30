# A ternary gate at 7 and its level-11 Hecke reading

**PROVED, with a FINITE-EXACT small-prime case split.** Swap the multiplier and divisor in the accelerated signed Collatz rule. A fixed-sign positive integer trajectory crosses the entire first gate of odd modulus \(q\ge5\) exactly when \(q\) is prime and 3 is a primitive root. The selected positive-sign blue incidence then leads to a tournament whose ordinary Hamilton count splits into one aliquot sum and one totient. Its comparison with the level-11 form admits five distinct 5-adic branches.

## Which integer trajectories cross?

For a positive integer \(x\) prime to 3, choose the unique sign \(\epsilon\in\{+1,-1\}\) for which \(3\mid2x+\epsilon\), then put
\[
 U(x)=(2x+\epsilon)/3^{v_3(2x+\epsilon)}.
\]
This is a single deterministic descent to 1, since \(U(x)\le(2x+1)/3<x\) for \(x>1\). “Fixed sign” means that the sign prescribed in the theorem occurs on each step of the segment. Write \(q=2m+1,\ M=m+1\). The first blue gate \(Z_{m+2}\) on \(0,\ldots,M\) points upward exactly on adjacent labels. Its Hamilton paths consist of increasing consecutive intervals, read from top interval to bottom interval, with no two consecutive singleton intervals. Reversing all the path arcs gives the next tournament. A palindromic interval-length word selects a blue incidence. [Gate grammar and endpoint compiler](../metagraph_gate_journey_exponential_shell_20261130/README.md)

When \(3\nmid q\), a modular step \(u\to v\) needs \(3^k v=2u+\epsilon\bmod q\) for some \(k\ge1\). Every finite compatible word has infinitely many positive integer lifts with the specified signs and exact valuations. Choose the terminal residue 1 or 2 modulo 3. Given a suffix specified modulo \(3^a\), the preceding residue is \((3^ky-\epsilon)/2\bmod 3^{a+k}\), where 2 is a unit. That preceding residue is prime to 3 and its numerator has exact valuation \(k\). CRT puts the resulting prefix residue and the desired initial residue modulo \(q\) on one positive start. Induction propagates the modular labels.

For the positive sign the only pole (source mapping to 0) is \(m\). Starting at zero would force the increasing path, which cannot depart \(m\) upwards. Thus every candidate consists of
\[
 [M],\quad[j,m],\quad[0,j-1]\qquad(1\le j<m).
\]
For the negative sign the pole is \(M\), so the candidates are the increasing path and the two intervals \([j,M],[0,j-1]\), \(1\le j\le M\). This also gives a converse at every full-order prime: every nonzero numerator can reach every nonzero label. Hence the numbers of compatible residue paths are \(m-1\) and \(m+2\) respectively. On the positive branch the unique palindromic word is \((1,m,1)\).

If \(3\mid q\), the zero label is impossible anywhere in the integer trajectory. Otherwise a composite \(q\) has smallest prime factor \(l\ge5\) and \(m\ge l\). Each candidate uses all but at most one ascent \(x\to x+1\) through the first \(m\) ascents. Modulo \(l\) the two source residues \(x=-1\) and \(2x+\epsilon=0\) forbid such an ascent, since precisely one side vanishes in each case. These residues are distinct because \(l\nmid 2-\epsilon\).

For prime \(p=q\), put \(H=\langle3\rangle\). With \(t=m\) or \(M\) on the positive or negative branch, respectively, at most one of the tests
\[
 R_\epsilon(y)=(2y-2+\epsilon)/y=-2(t+1-y)/y\ \in H,\qquad 1\le y\le t,
\]
can fail. For \(t\ge4\) at least one entire reflected pair passes. Thus \(4\in H\), and any failure must sit at the fixed center of reflection. It follows that \(R_+(y)\in H\) through \(L=\lfloor t/2\rfloor\) on the positive sign and through \(L=\lfloor t/6\rfloor\) on the negative sign, using \(R_-(3y)=R_+(y)\). If \(L\ge2\), the ratio \(R_+(2)=3/2\) forces \(2\in H\). Starting at 1, the two children \(2y-1,2y\) of every \(y\le L\) already in \(H\) also lie there. Induction fills \([1,2L]\). For \(p\ge256\) even the smaller bound \(2L\ge(p+1)/6-2\) exceeds \(2\sqrt p\). If \(a=\lfloor\sqrt p\rfloor\), an initial interval through \(2a\) generates the whole group: \(p-a^2\in[1,2a]\) gives \(-1\), then division \(p=ux+r\) for \(2a<x<p\) has \(1\le u\le a\) and \(0<r<x\), giving \(x=-r/u\bmod p\) by strong induction. The remaining primes \(5\le p<256\) are exhausted by the stated candidate lists with exact modular multiplication in [GATE.py](GATE.py).

At 7, there are two positive and five negative residue paths. One literal positive-sign orbit reads
\[
 2,546,212\longrightarrow565,825\longrightarrow4,657\longrightarrow115\longrightarrow77 .
\]
Its exponents are \(2,5,4,1\), and its residues are \(4,1,2,3,0\). At 11 both signs fail since \(3^5=1\bmod11\). These outcomes reverse the older binary-divisor results at both primes. [Binary fixed-sign theorem](../blue_gate_collatz_octant_20261130/WALKS.md)

**Simultaneous physical traversal.** For odd \(q>5\), one positive odd starting integer can produce the same gate path via the binary-divisor and ternary-divisor dynamics, each using its own fixed sign, if and only if \(q=p\) is prime and both 2 and 3 are primitive roots. That common path is necessarily increasing. Indeed a nonascending path must enter zero from a common pole. The binary pole on the board is \((p-\epsilon)/3\), while the ternary poles are \((p\pm1)/2\). Equality would force \(p\le5\). Conversely, at a double primitive-root prime, use the outside binary sign and the negative ternary sign, both allowing every ascent. Independently choose the exponent words and impose their starting cylinders modulo powers of 2 and 3 and the starting residue 0 modulo \(p\), by CRT. The earlier [binary cylinder construction](../blue_gate_collatz_octant_20261130/EDGES.md) ensures the resulting starts are odd. The two trajectories can differ as ordinary integers after the start.

## An aliquot sum and a totient count disjoint path families

For every \(m\ge2\), the ordinary number of Hamilton paths after flipping the blue word \((1,m,1)\) is
\[
 H_m=2^m-1+2\,3^{m-2}=s(2^m)+\varphi(3^{m-1}),\qquad s(n)=\sigma(n)-n.
\]
The count holds for every width, independently of primitive-root selection. At \(p=7\) it gives the five-vertex class of height \(13=7+6\). The word lands at exact blue distance two for \(m\ge3\) by the [fan-frame distance theorem](../metagraph_gate_journey_exponential_shell_20261130/README.md).

Start with transitive order from smaller to larger labels and reverse the pairs \((0,1),(0,m),(1,m+1),(m,m+1)\) by the endpoint compiler. Label the four boundary vertices \(A,B,C,D\) in increasing order. Each of the \(d=m-2\) interior vertices loses to \(A,B\), beats \(C,D\), and is transitive with its fellow interior vertices. Fix the order of the four boundary vertices in a Hamilton path. A gap between them (including either exterior gap) can receive a subsequence of interior vertices precisely when the preceding boundary vertex, if present, is \(A\) or \(B\), and the following one, if present, is \(C\) or \(D\). A gap between boundary vertices must receive something if the edge between them points backwards. The possible orders and their counts follow by assigning each interior vertex independently to a permitted gap, in increasing order within that gap.

| Boundary order | Permitted gaps | Required gaps | Paths |
|---|---:|---:|---:|
| \(CADB,DBCA\) | 3 each | 0 | \(3^d\) each |
| \(ADBC,BCAD\) | 2 each | 0 | \(2^d\) each |
| \(BDCA,DBAC\) | 2 each | 1 | \(2^d-1\) each |
| \(BADC\) | 1 | 0 | \(1\) |

Each other boundary order has an impossible required gap. Thus the first row counts the totient and the last three rows together count the aliquot sum. At \(m=2\) the same gap rule handles the empty interior.

## Five 5-adic branches for equality with the level-11 reading

Let \(f=\eta(z)^2\eta(11z)^2=\sum a_n Q^n\). For \(\ell=2,3\) put \(A_\ell(r)=a_{\ell^r}\), with \(A_\ell(-1)=0\). The initial traces are \(a_2=-2,\ a_3=-1\). Both Euler factors have \(1+\ell-a_\ell=5\). Their prime-power recurrence and \(A_\ell(0)=1\) therefore give \(A_\ell(r)\equiv\sigma(\ell^r)\pmod5\) for \(r\ge0\). Consequently
\[
 K_m=A_2(m-1)+2\big(A_3(m-2)-A_3(m-3)\big),
 \qquad H_m\equiv K_m\pmod5 .
\]
Indeed \(s(2^m)=\sigma(2^{m-1})\) and \(3^{m-2}=\sigma(3^{m-2})-\sigma(3^{m-3})\), setting the final sum to zero at \(m=2\). At the 7-modulus example the integers are \(13\) and \(-2\). [Level-11 newform and trace model](LEVEL.md)

Write \(D_m=H_m-K_m\). For \(r\ge2\), on the three classes \(m=2,3,0\bmod4\), the congruence \(D_m=0\bmod5^r\) selects exactly one class each modulo \(4\cdot5^{r-1}\). On \(m=1\bmod4\) it holds identically modulo 25. For \(r\ge3\) it selects exactly **two** classes modulo \(4\cdot5^{r-2}\) there. All five classes lift uniquely on their respective scales.

| Modulus of comparison | Three ordinary classes | Delayed class or classes |
|---|---|---|
| 25 | \(6,12,19\bmod20\) | \(1\bmod4\) |
| 125 | \(12,86,99\bmod100\) | \(1,13\bmod20\) |
| 625 | \(312,386,499\bmod500\) | \(1,33\bmod100\) |

For the proof each polynomial \(X^2-a_\ell X+\ell\) has distinct roots \(1,\ell\) modulo 5 and hence two unit roots \(\lambda,\mu\) in \(\mathbb Z_5\). The recurrence gives \(A_\ell(r)=(\lambda^{r+1}-\mu^{r+1})/(\lambda-\mu)\). This formula also defines all negative indices. Thus \(D_{a+4x}\) is a sum of constant multiples in \(\mathbb Z_5\) of powers \((1+5b)^x\), since every 5-adic unit has fourth power \(1\bmod5\). On the classes \(a=2,3,4\), expanding by the binomial theorem gives \(D_{a+4x}/5\) as a convergent power series with integral coefficients, affine modulo 5. Its intercept and slope modulo 5 are respectively \((1,4),(3,3),(2,4)\), obtained at \(x=0,1\). All slopes are units, so each root lifts uniquely at each power by Hensel's lemma.

For \(a=1\), the constant and linear terms of \(D_{1+4x}\) vanish modulo 25: the binomial expansion reduces to an affine polynomial there and evaluation at \(x=1,2\) gives zero. Dividing by 25 again yields an integral power series, now quadratic modulo 5. Terms of index \(j\ge3\) in the binomial basis disappear modulo 5 after division since \(j-2-v_5(j!)\ge1\). Evaluation at \(x=1,2,3\) gives \(3,3,0\bmod5\), hence the quadratic is \(x(x-3)\). Both roots are simple. This accounts for the two delayed lifts.

Two infinite branches have exact rational centers. Extending the recurrences backwards gives \(H_{-1}=K_{-1}=-23/54\) and \(H_1=K_1=5/3\). Therefore the \(m=3\bmod4\) branch always selects \(-1\bmod 4\cdot5^{r-1}\), while one delayed branch always selects \(1\bmod 4\cdot5^{r-2}\). These subminimum indices are centers in the exponent interpolation. The tournament family begins at \(m=2\). The primitive-root filter belongs to the gate traversal theorem, and the 5-adic comparison applies at every width in the family. Exact coverage of all odd targets remains open.

Run python3 -B GATE.py in this directory for the finite prime range, a direct permutation control through modulus 11, the 7-orbit, subset counts through order ten, and all five Hecke lifts through modulus \(5^5\).

## One arc changes the height by four, or a fifth boundary vertex makes two possible

**PROVED.** Reverse the outer arc \(A\to D\) of the four-boundary construction above. This changes \(H_m\) by exactly \(-4\) for every \(m\ge2\), including \(13\to9\) modulo-7 gate selection. In the gap proof, only the following changes survive, grouped by boundary order. Here \(0^0=1\) includes the empty receiver.

| Boundary order | Change |
|---|---:|
| \(ADBC,BCAD\) | \(-1\) each |
| \(BADC\) | \(-0^d\) |
| \(BDAC\) | \(2^d-2+0^d\) |
| \(CADB\) | \(-2^d\) |

There is a module version of this cancellation. Replace the transitive interior by any tournament \(X\) and define \(P_X(j)\) as the sum over assignments of its vertices to \(j\) labelled boxes of the product of the Hamilton counts of the induced subtournaments, taking \(H(\varnothing)=1\). Each box is one visit to the interior, and each required gap is handled by inclusion-exclusion. The same tables now hold with \(j^d\) replaced by \(P_X(j)\). In particular the outer flip always loses exactly \(4H(X)\).

With five boundary vertices, a constant gain of two is possible at midpoints \(1\bmod3\). Use a transitive order \(A,B,C,D,E\), reverse \(AE\) and \(BC\), and put a transitive module of \(d\ge1\) vertices below \(A,B\) and above \(C,D,E\), with the higher side beating the lower side. Reversing the single boundary arc \(C\to E\) gives ordinary heights \(M_d-1\) and \(M_d+1\), where
\[
                 M_d=9\,2^d+4\,3^d-2 .
\]
Thus \(d=1\) crosses the perfect number 28, with \(27\leftrightarrow29\). At every \(d\ge2\) the midpoint is \(1\bmod3\) and \(2\bmod4\). Explicitly the gap polynomials of these two tournaments have coefficient lists \((-1,-3,9,4)\) and \((-1,-1,9,4)\) in the ordered basis \(0^d,1^d,2^d,3^d\). The same proof for general \(X\) gives gain \(2H(X)\).

**FINITE-EXACT classification with an all-width consequence.** Consider every tournament on five labelled boundary vertices, every choice of which ones beat a uniform transitive module, and every boundary-arc reversal. Among unbounded midpoint families whose one-arc gain has absolute value 2 at every positive width, exactly six midpoint expressions occur:
\[
 6\,2^d,\quad 12\,2^d,\quad 9\,2^d+4\,3^d,\qquad
 9\,2^d-2,\quad 9\,2^d+4\,3^d-2,\quad 9\,2^d+12\,3^d-10.
\]
At \(d\ge2\), each of the first three is divisible by 3, and each of the last three is \(2\bmod4\). Hence none satisfies the simultaneous requirements \(M=1\bmod3,\ M=0\bmod4\) of \(E_{61}=2^{60}(2^{61}-1)\).

Here is the entire finite certificate rule. Relabel the cut so the first \(k\) boundary vertices beat the receiver, \(0\le k\le5\). For each of its \(5!\) boundary words count the \(g\) permitted gaps and the \(r\) among them required because a boundary edge points backwards. Discard the word if any backwards edge lacks an available gap. Its contribution is
\[
                   \sum_{j=0}^r(-1)^j\binom{r}{j}(g-j)^d .
\]
A gap uses either a vertex beating the receiver or the start, and either a vertex losing to it or the end. Thus \(g\le\min(k+1,6-k)\le3\). Sum the displayed coefficient vectors over the words, once for each of the \(6\cdot2^{10}\) cut/core choices. Compare two vectors for each of the ten individual flips. Linear independence of \(1,2^d,3^d\) on positive integer widths means an oriented gain of 2 needs matching coefficients at 2 and 3, and an increase of 2 at 1. Testing these integer conditions gives exactly the six displayed profiles. The exhaustive arithmetic, including the two specified core words above, appears in [GATE_CORES.py](GATE_CORES.py).

This classification also controls *isolated* gain-two coincidences at all \(d\ge19\). The absolute coefficient sum of each endpoint polynomial is at most \(5!\cdot2^3=960\). In the difference of two polynomials minus 2 the sum is therefore at most 1922. If the highest surviving base \(b\) were 2 or 3, its term would strictly dominate all lower terms for \(d\ge19\), since \((3/2)^{19}>1922\). Thus any gain of 2 at a single such width persists at all positive widths. Widths below 19 have at most 23 vertices, giving \(H\le23!<E_{61}-1\).

**The individual E61 neighbors are excluded as well.** Across all cut/core choices there are 111 distinct endpoint coefficient vectors, including their empty-receiver term. On the full range \(0\le d\le128\), evaluation of each vector in integers gives zero occurrences of either \(E_{61}-1\) or \(E_{61}+1\). Beyond this range, if some contributing boundary order has \(g\ge2\), put the first \(r\le3\) receiver vertices one per required gap and distribute the remaining ones independently between two permitted gaps. This gives at least \(2^{d-3}>E_{61}+1\) paths. If no such order exists, each order allows at most one assignment, hence \(H\le120\). Thus every tournament witnessing either prescribed value must have **at least six vertices outside every transitive homogeneous module**. A representation with fewer than five outside can move enough vertices from one end of the transitive module to the boundary to reach five without changing the tournament. Orders below five are immediate. This exclusion applies regardless of where a proposed flip lies. It does not address a nontransitive receiver or arbitrary larger boundary.

Run GATE_CORES.py with Python 3 for all endpoint signatures, the six midpoint families and the exact E61 scan.
