# The integer representation atlas: boxes, cuts, and programmable signed moments

This combines [mixed simplex bases](MIXED-SIMPLEX-BASES.md), [the five-rank census and square staircase](STAIRCASE-FOREST-FIVE-RANKS.md), [the twin-wheel two-sheet product](TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), [sum/product layers](../golden_105_210_pell_packing_20261204/CONSECUTIVE-SUM-PRODUCT.md), and [Zeckendorf color and carry tests](../collatz_crossings_20260926_potential_and_seeds.md). Different tags below are different promises. Unique factorization and Zeckendorf are universal normal forms; fixed-budget unsigned Pollock and the five-rank sum are not established here. The latter covers the whole tested prefix through 250 million. [Helfgott's ternary Goldbach](https://arxiv.org/abs/1312.7748) covers odd N>5 with three primes; it is not binary Goldbach or a prescribed doubled prime.

## 1. Three interfaces for a single number

**Boxes (multiplicative).** The prime factors, including repetitions, give radices of a rectangular index box of volume N. Prime ordering chooses a coordinate chart, not a new factorization. If N=u v and u=∑ a_i, v=∑ b_j are any positive additive representations, then the u×v box partitions into a_i×b_j boxes. This is a genuine way to tensor Zeckendorf packets, figurate sums, or prime-sum packets. Re-normalizing the resulting area list to Zeckendorf needs Fibonacci carry rules; adding rectangles does not preserve prime coordinates.

**Cuts (additive).** Place the parts of any ordered sum consecutively on [0,N). To combine k such sums, take the union of their cut positions. The result is the unique finest-needed interval overlay: its nonempty atoms are consecutive intervals, and every old part is a union of them. With r_i parts in view i, the atom count is at most 1+∑(r_i−1), exact when no cut is shared. For two views the overlaps give a sparse r×s matrix of nonnegative integers with the two part lists as margins; its nonzero cells number at most r+s−1. A third view composes by actual interval intersection, not by arbitrary pairing of matching sizes. This is the additive counterpart of keeping a named intermediate tiling.

**Moments (polynomial).** Polygonal, simplex and the usual five Platonic figurate values are integer-valued polynomials of the index. A signed replacement of equal-length index lists acts on their common Newton moment vector. The next section gives an exact amplifier that can prescribe a new coordinate without disturbing lower ones.

## 2. A general all-target theorem for signed replacements

Write B_j(x)=binom(x,j), and let a signed packet μ be a finite integer linear combination of evaluations at positive indices. Let Δ mean advancing that index by one minus the original evaluation. For level j choose the packet
Δ^(j−1)(ev_m−ev_n).
Since Δ B_k=B_(k−1), this vanishes on B_k for k<j, including constants, and gives exactly m−n on B_j. Choose positive m,n with the desired difference.

Therefore for any integers c_1,…,c_D there are two lists of positive indices of the same length, **at most 2^D−1 on each side**, whose signed Newton moments are exactly c_j. Run j from 1 to D, adjusting the remaining error at B_j; future packets cannot alter it. At level j the binomial signs use at most 2^(j−1) terms on each side, with repetition allowed. The same argument works if one prescribes just selected monic Newton-leading polynomials: take the levels in increasing degree and use only those levels. In particular all five signed differences of S_2,S_3,S_6,S_18,S_36 can be prescribed simultaneously (and independently) using equal-length index lists, with the explicit but large bound ∑2^(d−1). This is **not** a theorem about one positive term per rank.

For degree three the budget is **seven indices on each side**. The three operations are:
- one index displacement to set B_1;
- a difference of two neighboring pairs to set B_2 without moving B_1;
- a difference of two second-difference packets to set B_3 without moving B_1 or B_2.
This extends the old reflected-pair and signed square-staircase methods: it works at an arbitrary prescribed change, not just a selected gain on one rail.

The standard index polynomials have Newton coordinates:

| readout | B_1 | B_2 | B_3 |
| --- | ---: | ---: | ---: |
| s-gonal | 1 | s−2 | 0 |
| tetrahedral T | 1 | 2 | 1 |
| octahedral O | 1 | 4 | 4 |
| cube C | 1 | 6 | 6 |
| icosahedral I | 1 | 10 | 15 |
| dodecahedral D | 1 | 18 | 27 |

So a proposed **tuple of signed changes on a common index replacement** is possible exactly when
C≡O mod 2, I=8O−2C−5T, D=12O−2C−9T,
and any additionally specified polygonal readouts agree with the first row evaluated at the same moments. To recover them, s=(C−O)/2, b1=O−4s, b2=T−b1−s, b3=s−b2. This gives the exact compatibility lattice; the theorem above supplies the converse. In particular every N can be read as the *same signed change* by all polygonal and all five Platonic readouts: set (b1,b2,b3)=(N,0,0). The unsigned/common-index version cannot be bounded: S_36(j)>S_2(j) for j≥2, so if both sums on a single positive list equal N, every index must be 1, and N such indices are needed.

A direct unit move retains the earlier Pollock insight:
S_3(t+3)+3S_3(t+1) − (3S_3(t+2)+S_3(t))=1.
For t≥1 both sides are four positive tetrahedral terms (with repetitions); a common fifth term moves the baseline. It simultaneously changes octahedral, cubic, icosahedral and dodecahedral readings by 4,6,15,27. This is a geometric ladder of exact *gains*, not a selector for arbitrary starts. It is easy to generate the gain and hard to place the lower height, the same issue in a native tournament switch.

## 3. Prime cuts, Lemoine switches, and Pythagorean legs

**Prime cuts are forced seams inside a factor box.** In a distinct-prime Goldbach split N=p+q, gcd(p,N)=1. In a Lemoine split N=p+2q with distinct primes and p odd, gcd(p,N)=1 as well. Thus for every divisor d>1 of N the cut at p is strictly inside a block in the standard partition into consecutive blocks of width d. It splits one block at every nontrivial nested factor scale. The two summand views and the multiplicand box can share a refinement; they cannot in general share unsplit divisor blocks. In the Goldbach diagonal case p=q the obstruction can disappear: the cut sits exactly at the middle p-block.

**A fixed-prime Lemoine → Goldbach unit edit.** From N=p+2q, preserve p. The right neighbor N+1 has this Goldbach form iff 2q+1 is prime, and the left neighbor iff 2q−1 is prime (with distinctness of p and the new prime if required). Having both neighbors forces q=2 or q=3: the center 2q must be 4 or a multiple of 6. Thus the dyadic microcosm at 4 and the first macro center 6 give all the two-sided fixed-prime edits. Example: 69=47+2·11 and 70=47+23; 68 would require 47+21 and cannot hold the same mark. This is a transfer of a literal prime across a unit change, not a proof that all odd or all even targets admit their respective prime sums.

**A prime split almost makes a right triangle, but it must adjoin a root.** For positive a,b,
(a−b)^2 + (2√(ab))^2 = (a+b)^2.
Integral legs require ab to be a square, equivalently a and b have the same squarefree part. Distinct Goldbach primes fail this exact guard, as do p and 2q in a distinct-prime Lemoine split. By contrast disjoint prime-power packets p^i,q^j hit the integral gate precisely when i,j are both even. The cut p of the previous paragraph and the square class here are independent measurements of the same additive split. Conversely the odd/even legs of a primitive Euclid triple arise from a genuine square-plus-square split of the hypotenuse. This connects the prime exponent grammar to geometry without making a visual analogy do the arithmetic.

## 4. A shared worked example: 69, 70, and 217

| lens | 69 | 70 | 217 |
| --- | --- | --- | --- |
| prime factors | 3·23 | 2·5·7 | 7·31 |
| Zeckendorf | 55+13+1 | 55+13+2 | 144+55+13+5 |
| prime sum | 47+2·11 | 29+41, or 47+23 | 179+2·19 |
| triangle / pentagon | 66+3 | 55+15, or a single pentagonal value P_5(7) | 210+6+1 |
| tetrahedral | 35+20+10+4 | 35+35 | 120+56+20+20+1 |
| octahedral | 44+19+6 | 44+19+6+1 | 85+44+44+44 |
| ranks 2,3,6,18,36 (all positive) | (1,20,28,19,1) | (3,1,28,1,37) | (1,4,210,1,1) |
| extra | exact height near a tournament seam | 70=C(8,4), four-term cubic 27+27+8+8 | (6³+1), and an exact 31/217 tournament pair |

The ranks in the table are degree labels, not claimed optimal term counts. The 70 entry is also the two-sheet 5·7 wheel modulus and the number of balanced tests of eight states; these are additional readouts, not explanations of the additive identities by themselves.

There is measurable coupling at 70. The Goldbach cut 29 can be carried **without splitting any mixed-simplex term**, as 28+1 | 37+3+1. It cannot leave the three Zeckendorf parts whole, because 29 is not a subset sum of 55,13,2. The **minimum common interval overlay is exactly seven atoms** over all orderings of these three displayed representations. Proof: the Zeckendorf internal cuts can only be 2,13,15,55,57,68. None equals 29 or 41; only 2 and 68 are mixed-simplex subset sums, and they cannot both be Zeckendorf prefixes. Sharing 2 requires both units in the first prefix; sharing 68 leaves both units out of the prefix. A Goldbach cut requires a prefix with exactly one unit on either orientation (29=28+1 or 41=37+3+1), so it cannot be shared in the same order as the Zeckendorf cut. Hence at most one duplicated boundary among the seven boundaries. A witness attaining the lower bound has ordered mixed parts (28,1,3,1,37), Zeckendorf parts (55,13,2), and primes (29,41); the seven common atoms have sizes 28,1,3,1,22,13,2. Also forcing the two displayed tetrahedra adds the boundary 35, which cannot coincide with any mixed, Zeckendorf, or prime cut from these lists, so the minimum becomes eight. Here an arithmetical partition really does determine what must be split in another.

## 5. More routes for combining the list

| bridge | what it gives | what it does not give |
| --- | --- | --- |
| Prime powers → CRT addresses | Independent local guards; repeat with prime powers, not just primes | A positive integer witness or exact prime output |
| Factors → mixed-radix coordinates → digit carry | Explicit residue of the prime cut at every block size | Zeckendorf has different normalizing carry rules |
| Zeckendorf → Ferrers rows → moments | Normalize a positive Fibonacci packet before treating its cells as an index profile | Conjugating a Ferrers diagram need not preserve the Fibonacci weights |
| Fibonacci to multiplicative packets | F_(2r)=F_r L_r; the single 144 packet in 217 becomes the 8×18 box | Most factor products are not one Fibonacci packet |
| Zeckendorf + Goldbach | Whole-block refinement exists exactly when a selected prime is a subset sum of the canonical Fibonacci pieces | E.g. 42=34+8 forces a split for 19+23 |
| Sum/product → Pythagorean norm | Discriminant (a+b)^2−4ab recovers unordered factors, with a separate square-class test for integral legs | Neither sum nor product alone certifies the other |
| Prime masks → generating polynomials | [z^N] P(z)^2 counts ordered Goldbach witnesses, [z^N]P(z)P(z²) counts Lemoine witnesses | Zero coefficients cannot be conquered merely by changing variables |
| Unordered versus distinct prime choices | Subtract z^(2p) for distinct Goldbach; divide by two only if forgetting Goldbach order. Subtract z^(3p) for distinct Lemoine, without swapping its asymmetric roles | Counting without this subtraction silently changes the problem |
| Prime masks → square-sum and polygonal graphs | Retain edges a+b in a chosen figurate family, optionally with prime endpoints, and track the actual gap | Edge existence and Hamiltonicity are different predicates |
| Additive partitions → Euler partition product | ∏(1−u z^a)^−1 records counts by total and number of parts; replace factors by 1+u z^a for distinct parts | For Zeckendorf enforce nonadjacent indices in addition to distinctness |
| Prime factors → Euler Dirichlet product | Valuations are the independent exponents indexing multiplicative weights | This is not the additive partition product |
| Simplex → combinadics | Descending binomial ranks with a dimension-one remainder give a canonical mixed-rank code | Does not drop the rank-one remainder into the five selected ranks |
| Triangle + hexagonal → paired staircase | T_(2j−1)+T_(2j)=4j² gives one positive square via two adjacent tetrahedral layers | Needs subtraction of baselines to give a free shift |
| Squares → Gaussian norms; triangular lattice → Eisenstein norms | Add conjugation, representation by a form, angle, and prime packets | A norm certificate is not a prime-pair certificate |
| Prime factors → aliquot inverse fibre | σ from factorization, then reverse s(n)=σ(n)−n to form another noncanonical representation | Not all targets have preimages; a single image need not recover factorization |
| Continued fractions of readout ratios | Canonically grade rational handoffs, including ratios where one observer forgets a factor | A short encoding of a ratio does not recover the two joint configurations |
| Integer powers → matrix or tower addresses | CRT matrices can preserve a common sign count; an affine carry restores order | The same final matrix observer may hide distinct paths |
| Tournament counts → SCC tensor product | Ordered join multiplies path counts, directly compatible with prime factorization when the factors are realized | Missing atom heights cannot be supplied by factorization itself |
| Tournament tilings → interval refinement | Two sets of marked parts are joined by exact small middle interfaces; aggregate totals are their marginals | Dropping marks can invent paths that never compose |
| Chance of local fit → global test | The triangular/tetrahedral pair hits every residue modulo every m but has density zero | No fixed modular list implies exact unsigned representability |

The main unifying principle is not that the codes are equivalent. It is that **the legal operation tells us which information is cheap to keep**: boxes can tensor, cuts can refine, polynomial layers can cancel, and prime witnesses must remain literal. The most promising next joint search is to select a prime cut p that is simultaneously a legal subset sum of a Zeckendorf word and of the five-rank basis, then use the Newton packets as controlled moves on the leftover—not as a substitute for positive summands.

### A positive common prime cut at 112

The proposed joint selector does have exact witnesses. At the degree-57 triangle's even leg 112, use the distinct Goldbach primes 23+89. Both the Zeckendorf decomposition 21+2+89 and the five-rank positive list (45,4,7,19,37) admit the **same unsplit prime cut**, since 23=21+2=4+19. The ordered lists (21,2,89) and (19,4,45,7,37) have common refinement (19,2,2,45,7,37). Among orders that retain the cut at 23 this six-atom bound is sharp: on the 23-side neither possible Zeckendorf cut (2 or 21) equals the simplex cuts (4 or 19), and on the 89-side the three mixed pieces already require three atoms. Yet the factorization 112=2^4·7 cannot align at 23 on any nontrivial divisor scale. Thus the prime cut is invisible to two additive encodings as a need to split, but inevitable in the factor box; that distinction is observable on a single integer.
