# How many free arcs can two multiplication readings distinguish?

**PROVED.** On the signed-transpose wedge of an odd multiplication table, recording a tile's product and its blue mirror's product identifies every tile precisely at the odd primes and at 9, 15, 21. At the first failure, modulus 25, the same two readings describe single-arc changes with 3 and 2,049 ordinary Hamilton paths. At modulus 27 even the two readings together with the Hamilton count modulo 24 can agree. These are statements about framed tournaments and exact arithmetic observables.

## Which past constructions compose?

The [table-to-gate coordinate map](../ramanujan_collatz_eighth_wedge_20261130/README.md) aligns free arcs of a framed Hamilton path with a wedge, then computes the change of a product under reflection. The [blue/black incidence construction](../session130_blue_black_theorems_20261031/README.md) keeps marked tilings until after testing reflection, and the [integer-source table calculation](../chanpak_collatz_norm_clock_20261115/TABLES.md) keeps the signed additive intercept and the halving exponent on each branch. For a wildcard comparison a fixed sample (seed 106125, 22 of 139 matching result directories) returned the [triangular integer-dynamics classification](../hourglass_triangular_dynamics_20261103/README.md) and the [continuation-symmetry study](../session113_symmetry_consumers_20261030/README.md). Their distinction between a quadratic reading and a marked inverse suggests asking exactly which root of a quadratic a tile labels. A sum will be recoverable as an integer. Repeated roots and composite moduli still leave physical ambiguity.

## Collision classification

Write \(q=2m+1\ge3\), \(\alpha=m+1\), and take \(W=\{1\le a\le b\le m\}\). The blue mirror is \(R(a,b)=(\alpha-b,\alpha-a)\). Read the ordered signature
\[
 \sigma(a,b)=(P,P_R)=(ab,(\alpha-a)(\alpha-b))\pmod q.
\]
Since \(2\alpha\equiv1\pmod q\), the identity \(P-P_R=\alpha(a+b-\alpha)\) recovers the residue of \(s=a+b\), and \(2\le s\le q-1\) recovers its integer value. Thus the signature contains precisely \((s,P)\). It determines \((b-a)^2\equiv s^2-4P\pmod q\).

Two different tiles agreeing in \(s\) can be ordered uniquely as the outer and inner pairs
\[
 (a,a+d+e),\qquad (a+d,a+e),\qquad
 1\le d\le e,\quad a+d+e\le m .
\]
The inner product minus the outer one is \(de\). Consequently the number of unordered colliding tile pairs equals
\[
 \sum_{1\le d\le e,\ d+e<m,\ q\mid de}(m-d-e).
\]
The least possible separation \(d+e\) with \(q\mid de\) is \(\min_{uv=q}(u+v)\). Indeed \(u=\gcd(d,q)\) divides \(d\) and \(v=q/u\) divides \(e\), and each factorization is available in the opposite direction. At a prime the minimum exceeds \(m-1\). For a composite choose factors \(3\le u\le v\). The criterion \(u+v\le(q-3)/2=m-1\) is \((u-2)(v-2)\ge7\). This holds whenever \(u\ge5\) or \(u=3,v\ge9\), leaving only \(9,15,21\). This proves the classification.

At \(q=25\) the two collisions are \((1,11),(6,6)\) and their mirrors \((2,12),(7,7)\). At \(q=27\) the single collision is \((1,13),(4,10)\), both on the fixed line of the blue mirror. The differing placement already determines whether one free bit disappears with its mirror partner or on the fixed line itself.

There is a separate criterion on the fixed blue line. Here $2a+d+e=m+1$, so the same width condition requires $d+e$ to have the parity of $m+1$. For $q\equiv3\pmod4$ this permits odd factor pairs. For $q\equiv1\pmod4$ one needs one even term. Its smallest feasible sum is $\min_{uv=q,\,u\le v}(2u+v)$: remove the factor two from the even term before taking a gcd with $q$, and conversely double the smaller factor. For $u=3$ the inequality $2u+v\le(q-3)/2$ holds as soon as $v\ge15$. For $u=5$ it holds for $v\ge9$, and for $u\ge7$ it holds for all $v\ge u$. Testing the smaller moduli gives exactly the odd primes and $9,15,21,25,33$ for which the fixed blue line decodes uniquely.

## Ordinary path counts separate all tiles inside a signature

The tile \((a,b)\) corresponds to the free arc \((a-1,b+1)\) of the increasing path on vertices \(0,\dots,m+1\). Start at the transitive class and reverse just that arc. This is a physical perturbation of the source of the blue gate. The native move from the source reverses all free arcs at once.

If the reversed arc has length \(j-i\ge2\), the unique old spanning path survives. Every new path uses \(j\to i\). Every intermediate vertex belongs either before \(j\) or after \(i\) in ascending order, and every such assignment works. The exterior vertices form a forced increasing prefix and suffix. Hence the ordinary count is
\[
    H(a,b)=1+2^{b-a+1}.
\]
A signature and this count determine \(s\) and the exact difference \(b-a\), and therefore both labels. Conversely \(H\) is determined by the signature alone exactly at the injective moduli classified above. In a collision, the difference of the outer and inner counts is \(2^{e-d+1}(4^d-1)\). For any odd \(N\ge3\) the Hamilton residues coincide precisely when \(\operatorname{ord}_{N}(4)\mid d\).

Modulo 25 the colliding free arcs have counts 2,049 and 3 on 14 vertices. They agree modulo 11 and separate modulo 24. Modulo 27 the counts are 8,193 and 129 on 15 vertices, both 9 modulo 24. Thus 27 is the first odd table modulus where adding \(H\bmod24\) still allows a collision. In fact the exact list of moduli where $(P,P_R,H\bmod24)$ identifies **every** tile is the odd primes and $9,15,21,25$. Each collision already agrees modulo 3. By the difference formula it agrees modulo 8 if and only if $e-d\ge2$. For any nonsquare odd composite $q\ge27$ the admissible factor pair $d<e$ used above has $e-d\ge2$. For an odd square $q=s^2$ with $s\ge7$, take $d=s,e=2s$, so $d+e\le(q-3)/2$. The counts here are two separate one-arc perturbations of the same transitive tournament. Their difference need not be two.

## The joint edit forced by an ambiguous signature

A bit attached to a signature must toggle both of its colliding tiles together. The two resulting reversed arcs are nested, have no common endpoint, and have lengths $L=d+e+2$ and $V=e-d+2$. On a transitive source their simultaneous edit has the exact ordinary count
$$
 1+2^{L-1}+2^{V-1}+2^{2d-1}(3^{V-1}-1).
$$
To see the interaction, name the four rising labels $i<j<k<l$, with $j-i=l-k=d$ and $k-j=V$. With only the outer descent $l\to i$, some assignments use the inner arc in its old forward orientation. Precisely $2^{2d-1}$ do: put both endpoints $j,k$ in the same run, place all $V-1$ intervening labels in its opposite run, and choose either run for each of the $2d-2$ intermediate wing labels. A path with just the inner descent never uses the forward outer arc. When both descents are taken, choose their order in two ways. In either order each of the $2d-2$ intermediate wing labels can go into two of the three increasing runs. Each of the $V-1$ labels strictly inside the inner interval can go into **any of the three**. Ascending order inside each run is forced. Subtracting the forbidden one-descent assignments and adding the two-descent assignments gives the formula. Thus the positive mixed change has an exact three-run source. At $q=25$ it is 1,024, giving 3,075 paths after both edits. At $q=27$ it is 69,952, giving 78,273 paths on a reflection-fixed board.

## Optimal auxiliary information and the loss of blue tilings

For arbitrary odd \(q\), the largest number of tiles with the same signature can be calculated from only the two central sum lines, \(s=m,m+1\), ignoring an empty line. In fact at a fixed sum the differences \(t=b-a\) have parity \(s\) and range from zero or one through \(\min(s-2,2m-s)\). For each parity this interval is largest on one of the two stated lines; the other central neighbour has the same range as its mirror. Equal squares \(t^2\bmod q\) there count equal signatures on that line. Therefore the maximum square multiplicity within those two parity-restricted intervals is the exact minimum size of a supplementary alphabet sufficient to identify the tile: rank the possible differences inside each fibre. Any smaller alphabet fails on a largest fibre.

**Prime squares.** If \(q=p^2\) for an odd prime \(p\), the maximum fibre size is \(\lceil p/4\rceil\). If \(p\nmid t\) then \(u^2\equiv t^2\pmod{p^2}\) forces \(u\equiv\pm t\pmod{p^2}\), with at most one root in \([0,m-1]\). All other collisions come from \(p\mid t\), the square-zero class. At even sum these differences are \(0,2p,4p,\dots\), and at odd sum they are \(p,3p,5p,\dots\). Since \(m=(p^2-1)/2\) is even, the largest even-sum line gives \(1+\lfloor(m-2)/(2p)\rfloor=\lceil p/4\rceil\); the odd line gives \(\lfloor(m-1+p)/(2p)\rfloor=\lfloor(p+1)/4\rfloor\). In particular no alphabet of fixed finite size works for all table moduli. On each square-zero fibre the successive powers \(H-1\) grow by \(4^p\), so \(H\bmod N\), for odd \(N\ge3\), resolves **all** tiles at \(p^2\) precisely when the order of \(4^p\) modulo \(N\) is at least \(\lceil p/4\rceil\).

One can also count the framed path boards representable by an arbitrary Boolean predicate of \(\sigma\). With \(M=m(m+1)/2\) tiles and \(D=|\sigma(W)|\) distinct signatures, there are \(2^D\) such boards. If \(B\) signatures are fixed under swapping their two coordinates, then \(2^{(D+B)/2}\) such boards are fixed by blue reflection. Fixed signatures occur only on \(s=\alpha\), by the mirror discrepancy. Complementation of free arcs pairs distinct boards into native lines; it preserves blue reflection invariance. These counts concern framed boards before tournament isomorphism.

At \(q=p^2\) the loss \(M-D\) of independent free bits has the closed form
\[
 L_p=\frac{(p-3)(p^2-3p-2)}{8}.
\]
There are \(\sum_{j=0}^{(p-1)/2}(m-jp)=(p+1)(p+2)(p-1)/8\) tiles with \(p\mid b-a\). They contribute exactly \(2m-p\) signatures: every one of the \(m\) even sums permits difference zero, and the \(m-p\) odd sums from \(p+2\) to \(2m-p\) permit difference \(p\). Subtraction gives \(L_p\). On the fixed sum, \(\lfloor(p+1)/4\rfloor\) square-zero tiles coalesce to one signature. Consequently the loss of independent **blue** bits is
\[
 \frac{L_p+\lfloor(p+1)/4\rfloor-1}{2}.
\]
Modulo 25 the model sees \(2^{76}\) of the \(2^{78}\) framed boards and \(2^{41}\) of the \(2^{42}\) reflection-fixed boards. The absolute loss grows cubically in \(p\), even though the wedge size grows quartically.

## What a directed signed Collatz probe recovers

For every common affine operation \(f(x)=ux+v\) modulo \(q\),
\[
 f(a)f(b)=u^2P+uvs+v^2 .
\]
Thus the two stored products already determine **every** synchronous affine product probe, including products following any common prescribed signed Collatz branch word. No number of such probes can separate a collision. This is a statement about applying the same specified affine word to both coordinates.

Change only one coordinate using \(f(x)=(3x+\epsilon)/2^k\) with \(\epsilon=\pm1\). Record the branch label and the ordered-role reading \(U=f(a)b\bmod q\). Then
\[
         b=\epsilon(2^k U-3P)\pmod q,\qquad a=s-b.
\]
The interval for \(b\) recovers the actual integer. One asymmetric probe works at every odd modulus, even when a tile coordinate is a zero divisor. If an actual integer edge is required, the first coordinate may be represented by its odd lift modulo \(q\), and one records its actual valuation and sign. At \(q\ge3\) the positive odd lift has \(3x\pm1>0\), so either choice gives a defined valuation. The decoding also works for a formal modular branch with a prescribed exponent. Its input includes the branch label; the table alone cannot supply the valuation of an unspecified integer lift.

[Finite regression and reproduction](WILD.py). Run `python3 -B WILD.py` from this directory. The algebra above supplies the all-modulus quantifiers.
