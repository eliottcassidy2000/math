# Shared cube/octahedron/tetrahedron moves and an eight-summand bridge

**Octahedral:** every positive integer is a sum of at most eight positive octahedral numbers, using the previous finite seven-term certificate and the effective eight-term tail below. The seven-term conjecture is not settled.

**Tetrahedral:** every positive integer through **61,059,626,188,714,090** is a sum of at most five positive tetrahedral numbers. The same eight-term analytic bridge, with the corresponding computational lifts, also gives a global eight-term bound. This note does not assert novelty for the global tetrahedral eight-term bound.

## The proofs being transferred

The [formalized Wieferich–Kempner proof](https://isa-afp.org/entries/Wieferich_Kempner.html) uses three reflected cube pairs to reduce the main piece to a sum of three squares, then residue correction and a finite bridge. In the paper of [Basak–Dong–Saettone–Zaharescu, §9](https://arxiv.org/html/2608.08019v1#S9), three half-center pairs instead reduce to Gauss's three triangular numbers. Two free singletons simultaneously match a residue and stay in a box that leaves a positive, bounded remainder. This algebraic step, rather than the paper's circle-method asymptotic, gives their effective eight-term tails.

The original 13 and 21 are false. The paper proves the corrected optimal global bounds 15 for icosahedral and 22 for dodecahedral numbers, with witnesses 95 and 79. The cube bound 9 is sharp. For the dual cube and octahedron the proposed budgets \(9,7\) sum to \(E+4=16\) by \(V+F=E+2\); for the corrected icosahedron/dodecahedron pair the sum is \(37\), not \(E+4=34\). Thus vertex/face exchange organizes the pair templates but does not predict all-integer arithmetic.

## A literal shared seam

Set \(\Theta(x)=(x^3-x)/6\), so the standard tetrahedral index is \(x-1\). Write \(O(x)=(2x^3+x)/3\) and \(C(x)=x^3\). Then
\[
 O(x)=4\Theta(x)+x,\quad C(x)=6\Theta(x)+x.
\]
For an \(x\)-cube the diagonal has \(x\) sites. Off the diagonal, cycling the three coordinate positions and swapping the minimum/maximum coordinate values (leaving the middle value alone if there are three distinct values) are commuting actions of orders 3 and 2. They act freely in combination: a cyclic coordinate permutation cannot act as a transposition on three distinct values, and cannot interchange the multiplicity classes of two distinct values. Each of the six sections has \(\Theta(x)\) sites. For the octahedral square-layer model, split every square above and below the equator into one weak and one strict triangle. Break the equator into two strict triangles and its diagonal. Appending one equatorial strict triangle to each strict stack makes all four triangular stacks have \(\Theta(x)\) sites. The \(x\)-site diagonal is again the seam. The signed three-axis system is shared: opposite axial vertices of the octahedron are the opposite face normals of the cube. The 12 edge correspondences under duality preserve adjacency of the underlying axes, not the required additive budget.

## Effective analytic bridge

Write \(\Delta_j=j(j+1)/2\). For odd \(p\) and \(i=(p-1)/2-j\), direct expansion gives
\[
 \Theta(i)+\Theta(p-i)=\frac{p^3-p}{24}+p\Delta_j,\qquad
 O(i)+O(p-i)=\frac{p^3+5p}{6}+4p\Delta_j.
\]
Choose a prime \(p\) and two singleton indices \(u,v\in[p/16,5p/8]\). Use \(N/p^3\in[7/8,1]\) in the octahedral case and \(N/p^3\in[7/32,1/4]\) in the tetrahedral case. Such a prime \(p\ge10^{11}\) exists respectively for \(N\ge10^{33}\) and \(N\ge 10^{33}/4\): apply [Dusart's explicit prime interval](https://arxiv.org/html/1002.0442v1#S6.SS1.SSS3) at \(\sqrt[3]N\) or \(\sqrt[3]{4N}\), using the interval factor \(101/100\).

Let \(B\) be three times the constant part of the corresponding displayed identity, and \(f=O\) or \(\Theta\). Solve
\[
 f(u)+f(v)\equiv N-B\pmod p.
\]
In the octahedral case additionally place \(u\) in class 0 modulo 4 and \(v\) in class \(N-B\bmod4\); \(O(x)\equiv x\bmod4\). In the tetrahedral case no extra congruence is needed, and imposing any two fixed classes modulo 4 is harmless.

Here is a uniform explicit box count. After scaling, the curve is \(x^3+y^3+\lambda(x+y)=h\) with \(\lambda\ne0\). Any line component over the algebraic closure must have slope \(z^3=-1\); after substituting \(y=zx+d\), the quadratic coefficient forces \(d=0\), then the linear coefficient forces \(z=-1\), and \(h=0\). If \(h=0\), use the nonsingular conic \(x^2-xy+y^2+\lambda=0\). Otherwise the cubic is absolutely irreducible. The chosen affine component has at least \(p-2\sqrt p-10\) points by the Weil bound (or normalization and deletion of the bounded number of singular/infinite points). Nonzero linear characters are nonconstant on it. Use the [Bombieri–Weil bound as in §9.2](https://arxiv.org/html/2608.08019v1#S9.SS2) of \(6\sqrt p+9\) for those character sums. Each singleton progression has at least \(9p/64-2>0.14p\) choices; its normalized Fourier \(\ell^1\)-norm is at most \(2+\log p\), by the geometric-series bound and the harmonic sum. The zero mode therefore contributes more than \(p/52\), and the other modes cost at most \(7\sqrt p(2+\log p)^2\). At \(p=10^{11}\) the main term exceeds the error; \(\sqrt p/(2+\log p)^2\) then increases. The box contains an allowed pair.

The real windows above give an integer residual \(0<R<(p^2-1)/8\) after subtracting \(B+f(u)+f(v)\) and dividing by \(4p\) or \(p\). For the two lower endpoints use respectively \(19p^3/384-35p/12>0\) and \(19p^3/1536>0\). For the tetrahedral upper endpoint, the singleton terms sum to more than \(p/4\), which absorbs the \(-p/8\) correction in \(B\). Gauss gives \(R=\Delta_a+\Delta_b+\Delta_c\); each triangular index is at most \((p-3)/2\), so all six paired indices are positive. Tetrahedral index \(x=1\) merely denotes a zero term, which can be discarded.

For octahedral numbers, the [verified seven-term finite range](../pollock_trillion_seed_small_form_20261203/) extends past \(10^{33}\); thus this eight-term theorem closes the all-number eight-term bound. For tetrahedral numbers, the finite lifts in the next section exceed \(10^{33}/4\) with seven terms, so they likewise overlap the eight-term tail.

## Where the five-term transfer fails

With only two paired tetrahedral coordinates and one singleton the remaining quotient must satisfy \(R=\Delta_a+\Delta_b\), equivalently \(4R+1=(a+b+1)^2+(a-b)^2\). This is not Gauss's universal three-coordinate condition. For every prime \(p\ge17\) with \((13/p)=-1\), choose \(u=(p+1)/2\) and a positive \(R\equiv5\bmod9\) below \(p^2/32\). Set \(N=(p^3-p)/12+\Theta(u)+pR\). Any other allowed positive singleton has index at most \(p\), since \(N<\Theta(p+1)\). The congruence \(\Theta(v)=\Theta(u)\bmod p\) determines \(v=u\) uniquely: dividing the difference of the depressed cubics by \(v-u\) leaves a quadratic with discriminant \(4-3u^2=13/4\bmod p\). But \(4R+1\equiv3\bmod9\), which is incompatible with two squares. Thus the five-term equal-prime-center pattern fails on infinitely many charts, even with the correct singleton and positive residual. This does not exclude other charts or five-term sums. In fact \(p=47,R=5\) gives \(N=11183\), which is already a sum of just three tetrahedrals in the next section.

## Tournament score dynamics and the missing Collatz measurement

For marked tournament outdegrees \(d_i\), take \(x_i=d_i+1\). The three figurate totals are functions of the linear and cubic moments only. In a full tournament their linear term is fixed, \(\sum x_i=\binom{n+1}{2}\). At the score level a flip that transfers one win from a mark of index \(y\) to a mark of index \(x\) preserves \(x+y\); its tetrahedral change is \((x+y)(x-y+1)/2\). The octahedral and cubic changes are exactly four and six times this. Arbitrary lists with entries at least the prescribed internal outdegrees plus one can be realized by independent cross-edges to a sufficiently large unmarked core.

The two genuine marked score lists \((1,19,23)\) and \((3,15,25)\) have the same first and third moments, 43 and 19027, so their tetrahedral and octahedral totals match, 3164 and 12699. The second moments are 891 and 859. Applying the odd shortcut \(x\mapsto(3x+1)/2\) to every coordinate gives tetrahedral totals **11201 and 11183** and octahedral totals **44870 and 44798**. The minus shortcut reverses the signed differences. This is exact from the affine expansion of \(\sum (ax+b)^3\): the term \(3a^2b\sum x^2\) is nonzero on either odd branch. The three moments plus the list length suffice for any *prescribed common* affine branch; they do not choose mixed parities for the next step. Thus perfect agreement of all three shape counts is insufficient even with a common known parity. A further square-moment readout, or richer per-port data for mixed branches, is necessary.

## Finite tetrahedral replay

The same sorted-pair and segmented shifts as in the trillion seed were rerun with the ordinary tetrahedral sequence \(T(a)=a(a+1)(a+2)/6\). They find 241 four-term holes through 64 billion, maximum 343867, with SHA-256 **fade73b864d685efa5e6f5114199066ba5346dbc3e65b76545163702fa7e2c2f**. The segmented sufficient test reports zero survivors on \([64\text{ billion},256\text{ billion}]\) using at most the first 512 positive tetrahedrals for the fourth shift. The small five-term DP and 165897 predecessor-window checks (maximum depth three) then give inclusive endpoints:
- At most five: \(61{,}059{,}626{,}188{,}714{,}090\).
- At most six: \(7{,}112{,}543{,}846{,}530{,}669{,}997{,}112{,}025\).
- At most seven: \(8{,}941{,}928{,}196{,}220{,}893{,}426{,}858{,}418{,}385{,}625{,}961{,}743\).

For the lift from cutoff \(L\) with holes at most \(C\), use the greatest \(a\) satisfying \(G(a+1)-1\le L,\ G(a)+C\le L\), \(G(a)=T(a)-T(a-1)\). If the greedy residual is a hole and \(G(a)>C\), the preceding largest summand yields a residual in \((C,L]\). For smaller \(G(a)\) the replay checks predecessors individually. Once the five-term range has no holes the later lifts use \(C=0\).

    python3 check.py
    g++ -O3 -fopenmp -march=native seed.cpp -o seed
    g++ -O3 -fopenmp -march=native segmented.cpp -o segmented
    OMP_NUM_THREADS=8 ./seed 64000000000 > holes.txt
    tail -n +3 holes.txt | sha256sum
    OMP_NUM_THREADS=8 ./segmented 64000000000 256000000000 512
    g++ -O3 cover.cpp -o cover
    ./cover holes.txt 256000000000
