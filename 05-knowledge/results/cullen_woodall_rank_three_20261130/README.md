# What elliptic rank measures on a three-sheet Jacobian fiber

**PROVED and FINITE-EXACT.** An explicit orbit of the three-dimensional Keller counterexample gives three anchors for a square-sum graph. Elliptic rank governs how many common neighbors they have. Orienting contacts and filling in the remaining pairs gives a tournament in which one edge switches a Woodall Hamilton-path count to a Cullen count on infinitely many indices. Separate constructions supply ordinary sevenfold partners, including the 45-digit Cullen prime of index 141 and the 119-digit Woodall prime of index 384. The unrestricted prescribed-prime problem is **OPEN**. [Integer contacts and flip](CARRIER.md) · [Prime and Hamilton-path certificates](PRIMES.md)

## Why dimension three and rank three behave differently

The Keller map \(F\) has \(\det DF=-2\). For every rational \(d>0\), the fiber of \((-1/(4d^2),0,0)\) consists of three rational points with first coordinates \(-d,0,d\). All these fibers are carried into one another by an explicit change of scale. Local invertibility coexists with a failure of properness: \(F(s,-1/s,5/s^2)=(0,2/s,0)\) tends to the origin as its input escapes to infinity. Adjoining identity coordinates carries the counterexample to every dimension above three. The two-dimensional conjecture remains open. The mixed weights of this example are essential to its scaling argument; for strictly positive weights the repository proves invertibility in every dimension. [Formally verified counterexample](https://isa-afp.org/entries/Jacobian_Counterexample.html) · [Gao, fiber geometry](https://arxiv.org/abs/2608.00222) · [THM-1370, positively graded Keller maps](../../../01-canon/theorems/THM-1370-elliptic-jacobian-conjecture-all-dimensions.md)

The same numbers \(-d,0,d\) are the abscissae of the nonidentity 2-torsion of \(E_d:y^2=x^3-d^2x\). A common neighbor of the translated anchors imposes **three individual square conditions**. Their product determines a point on the cubic; all three together say that the point is twice another point over the chosen field. Quadratic twists preserve the three-sheet scheme and every multiplication map on the quotient by sign. The existence and growth of rational lifts can change. More generally the Jacobian *of a curve* enters the different identity \(\operatorname{rank}E^{(D)}(\mathbb Q(t))=\operatorname{rank}_{\mathbb Z}\operatorname{Hom}_{\mathbb Q}(\mathrm{Jac}(w^2=D(t)),E)\) for the smooth hyperelliptic setup with a rational point. An explicit genus-three curve in the companion work has only two independent maps to its chosen elliptic target. [Halving criterion](https://archive.mpim-bonn.mpg.de/id/eprint/3001/1/preprint_2016_32.pdf) · [Keller fibers and unsigned multiplication](JACOBIAN.md) · [Genus-three example with two elliptic quotients of the chosen isogeny class](../mazur_rank_seed_hyperelliptic_20261130/README.md)

## Rank in an actual graph

Set \(C_n=n2^n+1\), \(W_n=n2^n-1\). At index four their values \(65,63\) give \(K=\mathbb Q(\sqrt{65},\sqrt7)\). Fix positive labels \(1,2,3\) and one real embedding. Join distinct labels when their sum has a square root in the specified field. At logarithmic height at most \(T\), the number of common neighbors is

| Allowed labels | Allowed square roots | Growth |
|---|---|---|
| \(\mathbb Q\) | \(\mathbb Q\) | Zero |
| \(\mathbb Q\) | \(K\) | \(\Theta(T)\) |
| \(\mathbb Q(\sqrt7)\) | \(K\) | \(\Theta(T^{3/2})\) |
| \(K\) | \(K\) | \(\Theta(T^2)\) |

The four rational twists in the rank decomposition have ranks \(0,1,2,1\), giving total rank four. Over \(\mathbb Q(\sqrt7)\) the two relative twist ranks are one and three. Canonical height is a positive quadratic form on the free Mordell–Weil lattice; a height bound \(T\) gives a ball of radius of order \(\sqrt T\) in each applicable rank. The cubic's three rational roots stay fixed throughout. On adjoining \(\sqrt{30}\) and then \(\sqrt{22}\), the full ranks are **10 and 22**. The corresponding graph exponents are **5 and 11**, while rational labels still contribute only \(\Theta(T)\). This sharpens the explicit tower's earlier lower bounds 8 and 16. [Proof, subfield counts and exact rank calculations](SQUARES.md) · [Inherited twist characters and tower](../fano_multiquadratic_twist_tomography_20261130/README.md)

There is also a rank observable within the usual **integer** square-sum graph. Among the neighbors of vertex 1, count triples of the form \(4a^2-1,4b^2-1,4c^2-1\) with \(b^2-a^2=c^2-b^2=dL^2\) and \(\gcd(a,b,c,L)=1\). At largest vertex at most \(H\), their number is asymptotic to an explicit positive constant times \((\log H)^{r/2}\) for fixed squarefree \(d\) of rational twist rank \(r>0\). On the twist \(d=7\), signed multiples of \((25,120)\) give a Gauss disk count: a product bound on the two largest integer labels recovers the usual lattice-point count to \(O_\epsilon(R^\epsilon)\) at radius \(R\). This transfers discrepancy estimates in both directions; the missing bound on the disk remains open. [Primitive integer triples, regulator constant and disk transfer](JACOBIAN.md)

## Which counts survive as ordinary Hamilton paths

The anchors \(3,3363,6723\) and leaves \(1,2113,9406\) form an induced \(K_{3,3}\) in the integer square-sum graph. Their gap is \(3360=4^2\cdot210\), and \(210=7\cdot30\) is one of the octic field's twist classes. More generally every congruent gap class admits an infinite induced rational biclique with three fixed anchors; every finite portion has an integer realization at a common square scale. For four equally spaced distinct anchors, even one rational common neighbor is impossible by Fermat's four-squares theorem. [Construction and equality conditions](CARRIER.md) · [Fermat's four squares theorem](https://arxiv.org/abs/0712.3850)

Choose one leaf as terminal and orient the others as a tournament \(X\). Let \(h(X)\) count Hamilton paths and \(B(X)\) count covers by two ordered directed paths, with either slot allowed to be empty. On the resulting tournament a **single anchor flip** changes
\[
                  6B(X)-h(X)\quad\longrightarrow\quad 6B(X)+h(X).
\]
There are six ways to arrange two runs in \(X\) on either board. Reversing the edge creates two additional ways to arrange a single run. For \(j\ge1\) ordered leaves, \(B(X)=2^j\), \(h(X)=1\). This gives \(23\to25\) on six vertices, \(383\to385\) on ten, and \(W_n\to C_n\) whenever \(n=3\cdot2^r\). Every old spacer arc can survive successive vertex insertions. [Proof, labeled examples and limits for a synchronized upper flip](CARRIER.md)

Separate tournaments realize **all four** \(W_n,C_n,7W_n,7C_n\) for each \(n\ge3\) whose odd part lies in
\[
 \{1,3,5,7,13,15,47,75,81,115,123,141,181,249\}.
\]
There are exact ordinary single-flip witnesses for \(161\to175\), \(441\to455\), \(1113\to1127\), and \(2681\to2695\). On a different fixed 19-site board, distinguished primitive closed walks give the signed counts and their sevenfolds for **every** index. The factor \(n\) counts the possible times of crossing between two directed blocks, and the factor of seven counts endpoint phases. This marking allows repeated vertices. At \(n=2\) it gives 7, a forbidden ordinary Hamilton count; at \(n=3\) an ordinary 161-path tournament cannot carry the marked board's order-seven vertex symmetry. To close Chan–Pak one still needs a constructor for arbitrary admissible prime targets, with the ordinary path constraint enforced. [Marked walks, ordinary witnesses and primality proofs](PRIMES.md) · [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

The inherited [torsion-fiber identification](../cullen_woodall_keller_torsion_rank_20261130/README.md), [square-sum AP extension](../ap_triangle_common_neighbors_20261019.md) and [signed tournament readers](../chanpak_moonshine_prime_blocks_20261118/README.md) supply three independent starting points. The tests that distinguish them are the field of the square roots, primitivity under rescaling, and the number of allowed path runs. They implement the repository's [controlled-forgetting and changing-fiber tests](../../../00-navigation/META-PATTERNS.md#controlled-forgetting-and-unlabeled-quotients-require-a-sidecar). Each linked proof includes its reproduction commands.
