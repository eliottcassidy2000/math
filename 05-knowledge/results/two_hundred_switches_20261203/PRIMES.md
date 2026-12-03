# What the two new primes preserve

## Doubling the elliptic parameter

Keep the 5-twisted Tate curve \(A_t\), its degree-seven quotient \(B_t\), the dual isogeny \(\psi:B_t\to A_t\), and the golden unit \(u=(3+\sqrt5)/2\) from the [descent matrix](../septic_double_prime_seams_20261203/MATRIX.md). Both primes give the dimension pairs \((0,0),(2,0),(0,0)\) for the dual and forward Selmer groups at \(p,2p,7p\). The column of the specified unit distinguishes the doubled parameters.

| \(p\) | \(2p\) | Split-prime columns after the unit | Local test rows | Rational rank bounds for both curves |
|---:|---:|---|---|---|
| 2647 | 5294 | 79 | none | 0 through 2 |
| 3761 | 7522 | 109, 3761 | 425145794387 | 0 |

**PROVED with an exact computation.** At 7522 the unit fails locally. In the basis returned by the verifier the row over \(\mathbf F_7\) is \((1,1,1)\); the kernel is the plane of triples with zero sum. Changing the prime generators can change the last two column coordinates. The golden column is nonzero. Independently, the golden septic \(X^7-7X^5+14X^3-7X-3\) is irreducible modulo the row prime. This gives a concrete place distinguishing these data from 466 and 131074, where the golden class itself is everywhere locally admissible.

At 7522 PARI 2-descent gives rank upper bound zero on each curve. The two seven-torsion Galois constituents have nontrivial characters, so the rational Kummer contribution is trivial. All 48 nonzero classes in the displayed kernel therefore give genuine local-to-global obstructions. The forward Selmer group vanishes; for any \(z\in\Sha(B)[7]\), its image \(\psi z\) lies in the zero forward kernel on \(\Sha(A)\). Consequently \(\Sha(B_{7522})[7]\cong (\mathbb Z/7)^2\). The local obstructions for the unit and the global obstructions for the kernel concern different classes. [Local and global descent consequences](../septic_double_prime_seams_20261203/MATRIX.md) · [PARI documentation on ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

**OPEN here at 5294.** At this parameter the matrix has no rows and the specified golden class passes all local tests. The 2-descent gives \([0,2]\) on both isogenous curves, also at efforts 1 through 4. The sign is positive and the conductor is 103781740519236117850. An upper rank bound of zero or an explicit computation of the rational Kummer image would decide the proposed global conclusion. The earlier parameter 466 required an independent central-value argument even with identical 2-descent bounds. [Certified calculation at 466](../septic_double_prime_seams_20261203/DOUBLE233.md)

One precise unconditional consequence at 5294 is
\[
\dim_{\mathbf F_7}\Sha(B)[7]=2-\operatorname{rank}A(\mathbf Q).
\]
Indeed the zero forward Selmer group forces \(B(\mathbf Q)=\phi A(\mathbf Q)\) for the forward isogeny \(\phi\). Thus \(A(\mathbf Q)/\psi B(\mathbf Q)=A(\mathbf Q)/7A(\mathbf Q)\); its dimension is the rank since there is no rational 7-torsion. The dual Kummer exact sequence and the same argument identifying the seven-torsion with the dual kernel give the formula. In particular rank zero would certify the specified unit, while rank two would make every locally admissible class come from a rational point.

## Landing on the prime and its septuple

**FINITE-EXACT.** Each row below lands on its prescribed height by reversing a single arc in a strongly connected core. The five marked vertices simultaneously record \(H=2\sum_j \binom{j+1}{3}+1\) at the starting and finished boards after the indicated additional swaps in a downstream transitive chain. The indices are one plus marked outdegree. The same five physical marks are used at both ends of each row.

| \(H\) before and after | Core, full order | Marked endpoint product | Five indices before | Five indices after | Physical flips |
|---|---|---|---|---|---:|
| 2641 → **2647** | 13, 28 | \(3\cdot2\) | 2,8,11,14,15 | 3,8,11,14,15 | 2 |
| 18523 → **18529** | 15, 46 | \(3\cdot2\) | 2,5,11,29,31 | 3,5,11,29,31 | 2 |
| 3759 → **3761** | 14, 33 | \(1\cdot2\) | 3,4,10,15,19 | 2,4,11,16,18 | 5 |
| 26325 → **26327** | 15, 48 | \(1\cdot2\) | 13,15,25,28,33 | 13,14,24,29,33 | 4 |

Here \(18529=7\cdot2647\) and \(26327=7\cdot3761\). In the two landings for 2647 even the active suffix ranks coincide. The other two landings use the very same right-hand tournament, root, and editable arc, with different left factors. The two primes need different product values in the displayed constructions. The source heights in a pair differ from the targets by a common amount. Thus the factor of seven is exact at the target.

The one-return-arc join uses rooted profile \((h,R,e)\) on the left, where \(e\) counts ordinary paths ending at its root. Write the right profile in the dual orientation. The height is \(h h'+R R'-e e'\). Each reversal holds \(h',R'\) fixed while decreasing \(e'\) by two. The height gain is therefore exactly \(2e\). The factor two is also independently realized by paths from a specified site of an induced right subboard common to both states. For the right factor of the 18529 row, use local sites \(0,1,3,4\) and mark 4; for all other rows use \(0,1,2,3\) and mark 2. These readings use the physical orientation on the right. [THM-4866, one-return-arc formula](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

| Landing | Left profile | Right dual before | Right dual after | Right local sites reversed |
|---:|---|---|---|---|
| 2647 | 43,57,3 | 25,28,10 | 25,28,8 | 2,4 |
| 18529 | 239,375,3 | 29,31,11 | 29,31,9 | 0,2 |
| 3761 | 69,73,1 | 25,28,10 | 25,28,8 | 2,4 |
| 26327 | 107,845,1 | 25,28,10 | 25,28,8 | 2,4 |

The search enumerated rooted factors, retained physical one-arc changes with those two constant right coordinates, then matched candidate left profiles to the integer targets. Entropy certifies the actual arc among competing choices. On each full board the two labelled cuts in the verifier distinguish the desired core reversal from the unedited source and **every** one-arc neighbor obtained anywhere on the full board. The readings sum both directed cut ranks over \(\mathbf F_2\). Vertices are numbered from zero, left sites first, then physical right sites and the suffix in increasing outdegree order.

| Landing | Cut vertices, first measurement | Cut vertices, second measurement | Source → single core reversal |
|---:|---|---|---|
| 2647 | 1,7,8,11 | 6,9,10,11 | (8,8) → (6,8) |
| 18529 | 5,11,12,14 | 4,10,11,13 | (8,6) → (6,8) |
| 3761 | 4,8,12 | 0,8,12,13 | (6,7) → (4,6) |
| 26327 | 2,6,9,13 | 1,8,11,12 | (8,8) → (6,8) |

Separately, on the promised family consisting of every subset of the displayed physical flips, fixed cut lists of lengths 2, 2, 3 and 3 distinguish all 4, 4, 32 and 16 labelled states respectively. This second decoding task includes the changes of the five marked rows. No minimality assertion about query count is needed.

Run `python3 -B prime_switches.py` and `gp -fq prime_descent.gp` in this directory. The first checker recomputes both rooted profiles, the ordinary path counts, the marked path factor on the right, five fixed ranks, and every competing entropy signature. The elliptic checker includes the archived isogeny matrix controls and an independent prime-field test at 7522.
