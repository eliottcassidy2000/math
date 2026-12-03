# Chan–Pak edge budgets, octahedral increments and the 24 rotations

The pairs $\{24,25\}$ and $\{210,211\}$ encode the known forbidden tournament path counts with the **same** rule. Given $e$ available arc positions, take the largest $n$ for which $\binom n2\le e$. Both members of the first pair give seven sites; both members of the second give 21. The first pair sits near the middle of its budget interval and the second at its beginning. The independent proof that a tournament never has exactly 7 or 21 Hamiltonian paths uses the strong-component factorization and the minimum path count of a strong tournament. Whether every other positive odd count is attainable remains open. [Edge-budget inverse and physical witnesses](PAIRS.md) · [THM-1370, all-order exclusion](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)

## What these pairs measure

| Decimal pair | Largest tournament it can encode | Difference of its squares | Minimum positive octahedral terms for its entries |
|---|---:|---:|---|
| 24, 25 | 7 | $49=7^2$ | 4, 2 |
| 144, 145 | 17 | $289=17^2$ | 5, 5 |
| 176, 177 | 19 | 353 | 3, 4 |
| 180, 181 | 19 | $361=19^2$ | 5, 6 |
| 210, 211 | 21 | 421 | 4, 5 |
| 220, 221 | 21 | $441=21^2$ | 4, 5 |

**PROVED.** With $O(k)=(2k^3+k)/3$, the increment $h=O(k+1)-O(k)=2k(k+1)+1$ is precisely the hypotenuse of $(2k+1,h-1,h)$. This gives $(17,144,145)$, **$(19,180,181)$**, and $(21,220,221)$. The corresponding Moore degree parameters are 73, 91 and 111; all fail spectral integrality. The earlier triple $(15,112,113)$ gives the surviving degree 57. On seven octahedral slots one can produce both increments $h$ and $h-1$ by advancing one index and optionally spending a unit in another slot. Through the verified five-term range of $10^9$, the sole consecutive-leg pair whose two entries both exceed the five-term budget is $(60,61)$. [Increment theorem, six exceptional steps and exact witnesses](STEPS.md)

**FINITE-EXACT.** A single arc reversal realizes $353\to361$ on eight vertices, and another realizes $421\to441$. Eight is the first possible order. The primes 211 and 421 are also attainable as the lower heights of marked-product switches. The smallest strong donors each have eight sites. [Physical flips and the 31 small-donor prime targets](PAIRS.md) · [Prime witnesses and certificates](DONORS.md)

**PROVED with finite exact base.** No common donor of any order in the balanced one-contact construction lands on both $p$ and $7p$ with the same positive marked product for either $p=211$ or $421$. The surviving nine- and ten-site strong candidates have zero gain. For a reducible donor, every genuine neutral drop acts inside its final strong component, and a prime lower landing forces the preceding components to be transitive. For other primes a finite decision procedure reduces both donor and receiver orders to logarithmic size in the target. A common donor must have $\gcd(a,b)$ equal to one or three, where $a$ is its height and $b$ its marked split count. [All-order exclusion](DONORS.md) · [Strong enumeration](EAR-CERTIFICATE.md) · [Reduction to the last component](REDUCIBLE.md) · [General decision bound](FINITE-INVERSE.md)

Allowing two different donors changes the answer at $421$. An eight-site donor with a singleton receiver gives $425\to421$. A second eight-site donor with a five-site receiver gives $2951\to2947$. Each reversal subtracts four. The donor factor is the same five-site rooted tournament up to relabelling in both hosts. It supplies four paths starting at its distinguished vertex, and each receiver supplies one. [Explicit masks, marks and exact path counts](DONORS.md)

For the four displayed eight-site donor examples, the 56 labelled cuts of three sites against five recover the donor up to global converse. The direction of arc $(0,1)$ then predicts the unique edit at each specified target. In the $421/2947$ experiment those edits are $(1,3)$ and $(3,4)$. Every positive balanced landing on 211 reduces to the eight-site donor and requires the factor $4\cdot1$. Whether a different donor can reach 1477 with these same factors remains open beyond the search in the low-height certificate. [Entropy-selected edits](ENTROPY.md) · [Independent 1477 search](EAR-CERTIFICATE.md)

## What 12, 24 and 168 act on

* **A 24-coordinate Leech construction.** The simple group $\mathrm{GL}(3,2)$ of order 168 permutes the 24 members of one conjugacy class of order-seven elements. The cube rotations act freely and transitively on these coordinates. Exactly six labelled extended Golay codes are invariant for this action. Choose one of three families of 21 octads (eight-coordinate words) and one of two families of seven complementary dodecad pairs (twelve-coordinate words). Their span gives the entire code. Take a dodecad from each of the two different families: intersection in six coordinates recovers the incidence of a Fano point and a Fano line. The corresponding Leech lattices have 24,528, 1,488 or 1,152 common minimum vectors according to which choices agree. [Construction, exact classification and Leech intersections](GOLAY.md)
* **A Petersen packet.** The same 24 rotations label the 24 oriented five-cycles on five letters with one marked letter. Removing orientation gives twelve Petersen pentagons, and identifying complementary pentagons gives six splits. For each of the six Golay codes exactly one of three marked axes permits a nonconstant Golay word on these splits. On that axis either all 32 even subsets of the six faces are allowed, or the 16 patterns in which the three pairs of opposite faces have equal parities. Measuring the six fibre parities of an arbitrary codeword gives respectively $2^{11}$ or $2^{10}$ original words per attainable reading. In the 16-pattern case the intermediate twelve-pentagon measurements give $2^4,2^5,2^6$ lifts on the three axes. If the original notation meant **powers** rather than decimal integers, this realizes the requested powers as fibre sizes; the previous odd-address convention decodes their exponent sums to 9 and 21. [Packet quotient and its parity inverse](GOLAY.md) · [Earlier dyadic addresses and Moore minimum words](../chanpak_dyadic_moore_minimum_words_20261203/README.md)
* **A degree-57 cut, conditional on existence.** If a Moore graph has an equitable bipartition with 32 neighbors on the same side and 25 across, no order-seven symmetry preserves that cut. Every order-three symmetry preserving it fixes a Petersen graph, with one pentagon on each side. At a fixed vertex the remaining 30 same-side and 24 crossing neighbors force the 3-part of the cut stabilizer to have order at most three. These are restrictions on an actual lift of the cut. The twelve Petersen pentagons and their six splits already exist at the quotient level. [Proof and packet classification](MOORE.md) · [Prior chirality refinement](../fano_leech_moore_chiral_flags_20261203/README.md)
* **Seven octahedral summands.** Put the summands on the seven Fano points. The group of order 168 permutes the slots at fixed target. Marking a zero leaves a group of order 24. Each of the seven line sums can also be measured by the balanced dodecad intersections above. In the 180 known targets requiring more than five positive terms, the **unordered** sums distinguish all 19,846 arrangements up to Fano symmetry. Given any one of these 180 targets, six of the seven readings suffice; five can confuse different zero counts at 555. The twelve hardest targets cannot form a transitive orbit under this group, which has no subgroup of index twelve. A different prior occurrence of twelve, the nonrational Clebsch lines, gives $12\binom72=252$ real cancellation planes on seven indices. That count describes parameter planes. [Fano reconstruction and zero counts](OCTAHEDRAL.md) · [Clebsch line construction](../pollock_graph_cancellation_and_billion_seed_20261203/README.md)

**PROVED by finite linear reduction.** For arbitrary real weights on seven Fano points, supplying the unordered point weights together with the unordered line sums always determines the weighted plane up to isomorphism. For nonnegative octahedral weights, the line sums alone suffice for every target through 100,000. The proof checks the 18 pairs of different summand multisets in that range having both the same sum and the same sum of squares. A collision from exchanging just two line readings would require a specific repeated-difference identity among octahedral numbers; none occurs with displacement at most $10^{10}$. Full recovery at unrestricted octahedral height remains open. [Exact linear reduction and finite inverse](DECK.md)

Among the 19,846 weighted Fano orbits at the hard targets, 16,708 have trivial stabilizer. The full group of order 168 survives precisely at the two constant placements $42=7\cdot6$ and $308=7\cdot44$. With $q$ available weights the chance of a nonidentity symmetry for a uniformly labelled placement is asymptotic to $21/q^2$. [Exact symmetry polynomial and placements](FANO-GROWTH.md)

## What “exactly one zero” means

If the minimum number of positive summands is $c\le7$, the **maximum** possible number of zeros in seven slots is $7-c$. The supplied 168 and 12 counts refer to minima six and seven respectively. In the repository's certified five-term range through $10^9$, 155 of the 168 also have a representation with seven positive summands. The thirteen that force a zero are $11,16,29,34,36,49,54,67,72,74,128,212,219$. For example $42=19+19+1+1+1+1+0=7\cdot6$. All twelve minimum-seven targets force zero zero-terms. Exhaustiveness of the 180 exceptions for every integer remains conjectural. [Zero-slot enumeration](OCTAHEDRAL.md) · [Billion-range certificate](../pollock_graph_cancellation_and_billion_seed_20261203/README.md) · [Matpic essay](https://www.matpic.com/essays/five-pyramids-for-every-number/)

## Reproduction

Run these commands from this directory. The checks use NumPy, a C++17 compiler and the nauty programs `gentourng` and `labelg`.

~~~sh
python3 -B pairs_check.py
python3 -B donors.py
python3 -B ear_donors.py --independent-1477
python3 -B entropy_donors.py
python3 -B fano_stabilizers.py
python3 -B reducible_check.py
python3 -B octa_steps.py
python3 -B golay_flags.py
python3 -B moore_packets.py
python3 -B octa_fano.py
python3 -B deck_check.py
~~~
