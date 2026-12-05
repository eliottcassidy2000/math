# Moore follow-up: 170 long square routes at every anchor pair

This improves [the overnight bounds](MOORE-SQUARE-RETURNS.md) from 162 to **170** long squares in the 55-relay graph, and from 168 to **177** long routes in the full 56-permutation bank. The conclusions are conditional on the existence of a degree-57 Moore graph. A long square is a branch route whose return lifts at least one polygon of length at least 12; the bounds do not count disjoint or induced polygons.

## 1. An eight-part obstruction

A partial bank is a set of permutations of 56 addresses with pairwise distinct images at every address. Join two permutations by a short edge if their relative permutation has order two. Every relative permutation is fixed-point-free. A short clique has at most 8 members by the [elementary abelian orbit argument](MOORE-SQUARE-RETURNS.md).

**Claim.** The short-edge graph cannot induce a complete eight-partite graph with all parts nonempty and with at least 27 vertices outside every part.

Pick a part containing a missing pair and normalize the pair to the identity and \(B\). All common neighbors \(A\) of this pair are fixed-point-free involutions satisfying \(ABA=B^{-1}\); also \(B^{-1}A\) is fixed-point-free. Each \(A\) takes every \(B\)-cycle to another cycle of the same length. It cannot preserve one: the two maps \(A,B^{-1}A\) would then act as reflections with offsets differing by one, so one would fix an address. Consequently each cycle-length multiplicity \(m_h\) is even. For a fixed address on an \(h\)-cycle, sharpness allows at most \(h(m_h-1)\) common neighbors. This must be at least 27.

Choose seven representatives from the other parts. They commute since they are involutions with involutive relative products. At most \(\gcd(2,h)\) representatives can send a chosen cycle to the same destination. Indeed, the relative product of any two such representatives restricts to a translation of order at most two, and sharpness gives distinct offsets. Thus \(\gcd(2,h)(m_h-1)\ge7\). Each nonempty length stratum uses at least 30 addresses by these two inequalities (checking \(h\le 8\) directly, and for \(h\ge9\) even multiplicity and the second inequality require at least six cycles). There cannot be two strata. Testing divisors of 56 gives uniform cycle lengths \(2,4,7\); length 2 is the short case, so a missing pair has uniform length 4 or 7.

**Exclude length seven.** The seven commuting representatives send a chosen cycle \(O\) to all seven other cycles, once each. Take an extra common neighbor \(A\); it must send \(O\) to the same destination as a representative \(C_i\). It must belong to \(C_i\)'s part, since otherwise their relative product would be a translation of order two or less on \(O\), impossible by odd length and sharpness. Hence \(D=AC_i\) translates \(O\) by some nonzero \(t\bmod7\). The other six representatives commute with \(D\) and invert \(B\). Their elementary abelian 2-group acts on the cycles of \(B\), and the orbit of \(O\) has size eight because it contains \(O\) and six distinct images. Throughout this orbit, \(D\) acts by offsets \(t,-t\); every generator swaps the signs, so each sign has four slots. But all six generator images of \(O\) must have offset \(-t\). Contradiction.

**Exclude length four.** At this point every missing pair in the eight-partite graph has uniform relative length four. Fix \(O\) and a destination \(O'\) for common neighbors of the pair \(\mathrm{id},B\). Their reflected maps between \(O,O'\) have distinct offsets modulo four. Any pair in one part has odd offset difference because its relative permutation has uniform length four. Any pair from different parts has difference two because its relative permutation is a fixed-point-free involution. Three distinct offsets yield two odd differences and one difference of two. The odd differences force all three in the same part, contradicting the difference of two. Thus there are at most two common neighbors per destination, at most \(2\cdot13=26\). This contradicts 27 and proves the claim.

## 2. Counting long edges

Let \(t(n)\) be the number of within-part pairs in the balanced eight-partition of \(n\), and \(a(n)=n-1-\lfloor20n/23\rfloor\). Start at \(n=31\): Turán's theorem bounds the number of long pairs below by \(t(31)\), and equality is forbidden by the claim since all parts have size 3 or 4. Thus \(b(31)=t(31)+1=46\). Induct for \(32\le n\le56\) with \(b(n)=b(n-1)+a(n)\).

If some vertex has short degree at most \(\lfloor20n/23\rfloor\), remove it and apply induction. Otherwise apply the [Andrásfai–Erdős–Sós minimum-degree theorem](https://www.sciencedirect.com/science/article/pii/0012365X74901332): the short graph is \(K_9\)-free and minimum degree is greater than \(20n/23\), so it is eight-colorable. Each color class has size at most \(a(n)\); thus \(8a(n)\ge n\). If there were fewer than \(b(n)\) long pairs, at most \(d=b(n)-1-t(n)\) cross-part edges would be missing. Every part has size at least \(n-7a(n)\). In all cases where \(8a(n)\ge n\), the table gives \(d<(n-7a(n))^2\). Selecting one vertex uniformly from each part then yields fewer than one missing edge in expectation, so a complete set of representatives exists. Delete at most \(d\) other vertices, one nonrepresentative endpoint per missing cross edge. The remaining induced complete eight-partite graph is forbidden because at least \(n-d-a(n)\ge27\) vertices lie outside every part.

| \(n\) | \(a(n)\) | \(b(n)\) | \(t(n)\) | \(d\) | \(n-d-a(n)\) |
|---:|---:|---:|---:|---:|---:|
| 32 | 4 | 50 | 48 | 1 | 27 |
| 39 | 5 | 79 | 76 | 2 | 32 |
| 40 | 5 | 84 | 80 | 3 | 32 |
| 47 | 6 | 120 | 115 | 4 | 37 |
| 48 | 6 | 126 | 120 | 5 | 37 |
| 54 | 7 | 163 | 156 | 6 | 41 |
| 55 | 7 | 170 | 162 | 7 | 41 |
| 56 | 7 | 177 | 168 | 8 | 41 |

A missing pair of relays is a long square. For the full bank missing pairs with the identity are long triangles, so there are at least \(\max(170,177-b)\) squares when \(b\) triangles are long. There are 1,596 unordered anchors at a fixed root. Every branch square is seen twice and every branch triangle three times. In the notation \(T,S\) for long branch triangles and squares, this gives **\(S\ge135,660\)** and **\(3T+2S\ge282,492\)**.

This is not the same hypothesis as placing all rooted matchings in a regular group of derangements, which [Smith and Montemanni, §7](https://www.mdpi.com/2227-7390/14/23/4318) separately exclude. The short graph here is on a bank of permutations that need not be closed under composition.
