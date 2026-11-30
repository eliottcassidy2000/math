# A primitive-root test for walking the first blue gate

**PROVED.** Take the multiplication table modulo an odd integer $q\ge3$. Its signed triangular wedge is the free board of the first blue metagraph move at order $n=(q+3)/2$. Label this gate $0,\ldots,n-1$ in the original ascending order. Fix either the usual $3x+1$ rule or the $3x-1$ rule, dividing out the exact power of two at each odd step. Some **positive integer trajectory** traces a Hamilton path of the gate in its first $n$ odd residues modulo $q$ if and only if **$q$ is prime and 2 is a primitive root modulo $q$**. The test is unconditional at each modulus. [Proof, construction and counts](WALKS.md) · [Elementary multiplicative-order argument](ORDER.md)

The same successful moduli work for strictly alternating signs, starting with either sign. Allowing signs to be chosen freely adds exactly **7 and 17**, with three extra paths at 7 and two at 17. No composite modulus works even with free signs. The prime classification in this larger model uses a character-sum bound and a finite sieve; the fixed-sign classification has an elementary proof. [Variable-sign theorem and certificate](FREE.md)

## From one eighth to one blue line

Write $q=2m+1$. Signs in either index and transposition recover every nonzero table entry from $1\le a\le b\le m$. Off the diagonal of the wedge each tile accounts for eight table cells; on it each accounts for four. Thus the stored fraction of the *nonzero-index* table is $(m+1)/(8m)$. For instance at modulus 11 these fifteen entries recover the entire $10\times10$ table:

| $a$ against $b$ | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 2 | 3 | 4 | 5 |
| 2 | | 4 | 6 | 8 | 10 |
| 3 | | | 9 | 1 | 4 |
| 4 | | | | 5 | 9 |
| 5 | | | | | 3 |

Send $(a,b)$ to $(a-1,b+1)$. These are precisely the nonconsecutive vertex pairs of the increasing Hamilton path at order $m+2$. The transitive class has a unique incidence, which is blue. Following it keeps the ascending path edges and reverses every long edge, producing the strong class $Z_n$. This is a move among framed tournaments. The wedge provides the addresses; its numerical residues and the tournament's orientation bits have distinct roles. [Original table wedge](../tiling_modular_atoms_20261003.md) · [Whole-board identification](../ramanujan_collatz_eighth_wedge_20261130/README.md) · [Native metagraph move](../metagraph_gate_journey_exponential_shell_20261130/README.md)

At modulus 11 the gate has 31 Hamilton paths. Here is how the table identifies the blue ones. A tile for vertices $i,j$ and its mirror have products whose difference gives $i+j$. Along a Hamilton path record these consecutive sums. The first two sums locate the start, and subtraction then recovers the entire path. At the native modulus the path gives a blue incidence precisely when opposite entries in its sum word add to **one** modulo $q$ (for $n\ge4$). Thus at order seven the table distinguishes five blue words and thirteen pairs of other words. This word decoder works at every odd reading modulus at least $n$; at each smaller odd modulus there are two paths whose entire vertex-residue words already agree. [Sharp decoder and proof](WORDS.md)

## How arithmetic picks the next blue move

For an admissible prime $p>5$, put $\epsilon=+1$ if $p=1\pmod3$ and $\epsilon=-1$ if $p=-1\pmod3$. The only gate label that can enter 0 is $t=(p-\epsilon)/3$, using that sign. The opposite sign forces the ascending path and returns along the blue line to the transitive class. The sign $\epsilon$ selects a unique *outgoing blue* path. With $h=n-t-1$, its three ascending intervals have lengths $(h,t+1-h,h)$, and the next tournament has blue distance exactly two from transitive. Under **any** schedule of signs, the sign at step $t$ alone chooses between these two blue paths; their other step labels impose no sign restrictions. Every other path selected by the fixed inside sign is black and its reflected partner fails that branch test. [Counting and blue selection](WALKS.md#how-many-paths-and-which-blue-line)

At **11**, the plus branch selects the ascending path. The minus branch permits four paths, of which the blue one is $(5,6,2,3,4,0,1)$. Its sum word is $(0,8,5,7,4,1)$; opposite entries sum to 1 modulo 11. The next tournament has **85** ordinary Hamilton paths. At **13**, the plus branch supplies the blue exit, with block lengths $(3,2,3)$, reaching **105** ordinary paths. At **59 and 61** the analogous outputs are **23,221,108,737 and 30,960,779,265**. The old three-run formula turns these modularly selected paths into ordinary Chan–Pak witnesses. [Three-run formula](../blue_gate_spectrum_20261117/README.md#3-a-three-run-family-with-actual-7p-witnesses) · [Twin-modulus calculation](WALKS.md#the-ordinary-tournament-counts-reached-by-these-blue-paths)

The primitive-root criterion has a second interpretation directly on the signed table. Starting from the sign pair $\{1,-1\}$, doubling must visit **every nonzero sign pair**, and the first return to the starting pair must arrive on the **negative** sheet. For composite moduli the orbit of a unit cannot visit nonunits. For a prime the two conditions say exactly that the order of 2 is $p-1$. Equivalently the cyclotomic polynomial $\Phi_p$ is irreducible over $\mathbb F_2$, since its roots are permuted by Frobenius through the doubling orbit. At 11 the rotation field has 1024 elements, while its inverse pairs already live over 32. At 23 the inverse pairs also form a full orbit, but the first return has positive sign: the two inverse rotations are in different Frobenius orbits. The arithmetic gate distinguishes them. [Binary polygon return and chord fields](../polygon67_nested_blue_61_63_20261130/README.md) · [Torus-knot rotations and the prime codes](../frozen_flow_torus_knots_prime_codes_20261130/README.md)

## The same criterion in the quadratic dynamics of $x^2-2$

**PROVED.** Start the folded doubling map at $b=1$ and iterate $b\mapsto\min(2b,q-2b)$ on the half-table indices $1,\ldots,m$. This is the tent map in coordinates $2b/q$. Record a sign change whenever $b>q/4$. If the orbit visits all $m$ indices, the sign on first return is negative precisely at $q\equiv3,5\pmod8$: the number of changes is $m-\lfloor q/4\rfloor$. This turns the table test into a single orbit on its first row of sign representatives.

In real coordinates take $F(x)=x^2-2$ and $x_q=2\cos(2\pi/q)$. A fixed-sign integer trajectory traverses the gate exactly when $x_q$ has period $m$ under $F$ and its period multiplier is **$-2^m$**. Indeed $F^j(2\cos\theta)=2\cos(2^j\theta)$ and
$$
      (F^j)'(2\cos\theta)=2^j\frac{\sin(2^j\theta)}{\sin\theta}.
$$
At the first return, $2^j\equiv\pm1\pmod q$, and the derivative records the sign that taking the cosine erased. Period $m$ with negative sign means order $2m=q-1$, which also forces primality. This connects the real quadratic dynamics and the binary Frobenius calculation through the same exponent doubling. The periodic starting point here is generally algebraic.

The free-sign exceptions fail opposite tests. At **7** the folded orbit visits all three indices but its real multiplier is **$+8$**. At **17** the multiplier is negative, **$-16$**, but it returns after four of the eight indices. At **11** the orbit has period five and multiplier **$-32$**, passing both tests. [Quadratic dynamics and rational-cycle contrast](../hyperelliptic_kernel_catalan_20261129/README.md)

## What follows when more information is forgotten?

| Observation retained | Result |
|---|---|
| A single free tile's product and its mirror product | Every tile is identifiable exactly at odd primes and at 9, 15, 21. At 25 two indistinguishable tiles give ordinary heights 3 and 2,049 upon reversing their respective arcs. Adding the height modulo 24 rescues 25 and first fails at 27. [Static inverse](WILD.md) |
| All reversal choices on tiles with a common reading | The arcs are nested. More generally for a noncrossing matching each $k$-arc mixed difference is a positive multiple of $2^k$. After $r$ such reversals the next gains at least $2\cdot3^r$. Therefore independent unit corrections for Chan–Pak need a different placement. The first triple of indistinguishable tiles is at 75, and the first on the fixed blue line is at 105. [Noncrossing theorem](NEST.md) |
| Chronological paired readings, with marked valuations | A constant-sign word reveals every starting residue iff $\gcd(q,2^{k_0}+3,\ldots,2^{k_{L-1}}+3)=1$. A change of sign always restores unique recovery. At both 7 and 21 the density among odd starts of an ambiguous plus record of length $L$ is $(6/7)(2/7)^L$. At 49 the fixed integer 1 has seven compatible residue classes at every finite observation depth. [Directed inverse and density](EDGES.md) |
| The directed residue graphs with sign labels erased | Comparing valuation layers 1 and 2 recovers all the coordinate distinctions available from the full collection of layers. A single layer first leaves six possible enrichments at 27. The overlap for valuations separated by $t$ has offset $(2^t-(-1)^t)/3$, also the number of proper three-colourings of a length-$t$ path with distinct specified endpoint colours. [Arithmetic reconstruction](TABLE.md) |
| Majority directions between fibres of an affine row | A row with kernel size $d$ projects the full residue gate $Z_N$ to $Z_{N/d}$. Its ordinary majority margin is $d$ and its closing-edge margin is $3d-2$ when the image has at least three vertices. Thus kernel three leaves margin seven. The section formula at $N=15$ gives 162 selections with one path, 56 with three, 14 with five and 11 with nine. This uses a gate on **all** row indices, a second scale from the half-table gate above. [Quotients, path lifts and generating functions](GATE.md) |

The inheritance pass began with the first-gate composition grammar, the 9-versus-11 failure of row invertibility, and the corrected boundary count for the eighth wedge. It retained three usually discarded quantities: the sign on a doubling return, the directed predecessor of zero, and the individual products in a reflected pair. A seeded archive search also recovered the triangular-dynamics and continuation-symmetry notes that supplied the quadratic inverse perspective. [Search provenance](WILD.md#which-past-constructions-compose)

These results give finite positive Collatz trajectories, exact blue metagraph moves, and constraints on ordinary path-count constructions. The unrestricted Chan–Pak range and the one-arc crossing at $E_{61}$ remain open.
