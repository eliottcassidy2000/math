# Fibonacci return addresses: exact occupancy and the first collisions

This extends [the five-step golden packing lattice](../golden_eleven_third_gap_wheel_20261203/README.md) and [the perfect-chart classifications](../pair_triple_address_rigidity_20261203/README.md). It is an address theorem, not a theorem about absolute Hamiltonian path heights.

Let O=Z[φ], φ²=φ+1, R_n=O/(φ^n−1), n≥3. Take the n labelled positions with values 1,φ,…,φ^(n−1). The [canonical legal-word theorem THM-4592](../../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) says every nonzero address has a unique word with no cyclic adjacent ones. For zero choose the empty word; the other legal words at zero are precisely the even-period alternators. The older theorem contains the rational Collatz parity dictionary and not the unrestricted occupancy results below.

## One construction for the small perfect charts

For pairs, adjacent positions compress by φ^i+φ^(i+1)=φ^(i+2), while the nonadjacent ones are precisely the canonical words of weight two (unless an even alternator, which has weight two only at n=4). Hence pairs are injective at all n≥5 and at n=3. The complete nonzero bijections in this return family are:

| Period n | Additive group | k for exact once-each nonzero coverage |
|---:|---|---|
| 3 | C₂² | 1,2 |
| 4 | C₅ | 1,3 |
| 5 | C₁₁ | 2,3 |
| 6 | C₄² | 2,4 |

There are no others for n≥3. The groups at 3 and 6 follow from φ³−1=2φ and φ⁶−1=4φ³. The norm at periods 4,5 gives 5,11. Thus one Fibonacci-return construction provides three of the nontrivial pair-chart orders (4,11,16) and both perfect triple charts (5,11), with the order-16 chart specifically on C₄². It does not synthesize the other two algebraic pair-chart orders 2 and 7 here. At period five, the quotient is the same eleven-cell packing lattice and the same Paley pair/triangle address space, not just an isomorphic group of unrelated provenance.

## Exact weight filtration

Let w(a) be the weight of the canonical word for nonzero address a. For k≤floor(n/2), a is a k-position sum iff 1≤w(a)≤k. For k>floor(n/2), negate the corresponding (n−k)-sum image, since the full word sums to zero. The only zero words are empty, full, and (if n is even) the two alternators. The image count for k≤floor(n/2), excluding zero, is
\[
 \sum_{j=1}^k \frac{n}{n-j}\binom{n-j}{j},
\]
omitting j=n/2 when n is even. Indeed the summands count size-j independent sets on a labelled cycle; count them by distinguishing an occupied position and distributing the zeros into j positive circular gaps. In particular at period 7, the 21 pair sums miss precisely seven addresses, and the 35 triples then cover all 28. The missed addresses form one rotation orbit of canonical words of weight three.

Proof of minimality and the full transfer. For two words A canonical and B arbitrary with the same address, omit the full B for the moment. Write t(D)=(∑D_i φ^i)/(φ^n−1) and c=t(B)−t(A)∈Z[φ]. Cyclically shift indices upward, with wrapped high digits b,a; then c'=φc−(b−a). The canonical real value lies in [0,1), by grouping the backwards infinite expansion into adjacent pairs and comparing to the extremal alternator. The nonfull B value lies in [0,φ), so −1<c<φ. In the conjugate embedding ψ=−1/φ one has t(D)'=−∑_{j≥0}D_{j mod n}ψ^j∈[−φ,1]. Since the canonical word is not an alternator, its bound is strict; thus |c'_{alg}|<φ² in the conjugate embedding. If c=x+yφ with x,y integers, then |y|<(φ+φ²)/√5<2. Substituting y=−1,0,1 into the two bounds gives {0,1,r,−r}, r=φ−1. The state −r has no allowable incoming transition, so is absent on a cyclic path. Among the others the nonzero digit differences are −1 on 0→1 and +1 on 1→r and r→0. Balance at state 1, or counting closed excursions, gives total digit surplus equal to the number of departures from r. This proves minimality. The identity 001→110 in ascending positional order raises the weight by one without changing the address. If the weight is positive and below k≤floor(n/2), there are more zeros than ones, so a run of at least two zeros before a one exists. Iterate. The transfer at A=0 below also gives the claimed zero fibre, with the previously omitted full B restored.

In row/column order (0,1,r), the matrices for canonical digits 0 and 1 are
\[
 M_0=\begin{pmatrix}1&0&0\\0&0&1\\z&z&0\end{pmatrix},
 \qquad M_1=\begin{pmatrix}1&1&0\\0&0&0\\0&z&0\end{pmatrix}.
\]
Multiplying in descending digit order, the trace times z^(weight(A)) is the fibre polynomial; at zero add z^n. The matrices read one B digit per transition via the difference, recording z on departures from r. Conversely any closed carry telescopes to the required congruence, and the actual real sum fixes the carry uniquely. The distinction between spectra of a transfer, joint words, and physically realized heights is the same one made in earlier covariance and matrix-clock work.

## What the first collisions look like

A canonical word read in matrix order admits an especially simple packing interpretation. A carry path that visits 0 consists of stretches staying there and disjoint excursions. An excursion with t departures from r occupies a consecutive rod of length 2t+1, of pattern 1 0 (* 0)^(t−1) 0, where * is an arbitrary canonical digit. It costs t units of excess weight. A carry that never visits 0 alternates 1,r, giving only the even-period boundary term of excess n/2. This hard-rod interpretation retains the actual positions, unlike an unmarked fibre size.

- For nonzero canonical words the first excess coefficient is the number of occupied positions followed (in reading order) by two zeros. These are exactly the length-three rods; no even-period boundary walk has excess one for n≥3.
- For period n≥7, every triple address of weight three or one is unique: a weight-three address has no excess; a weight-one address has exactly one allowed length-five rod. For weight two, there is one representative for each occupied site followed by two zeros. There are **exactly n(n−5)/2 double triple fibres**, one for every pair at cyclic separation at least three in both directions. There are no higher triple fibres in this range. Each such collision includes the two triples made by expanding either point, with disjoint six-position union.
- Adding a common set outside the union of those six positions propagates a collision to **every weight 3 through n−3**. Combine this with the image criterion and complementing to prove the complete perfect-chart table above. In particular the loss of injectivity past the small periods is a legal, executable move, not a pigeonhole guess.
- For n=3j and canonical word (100)^j in matrix order, the entire fibre is exactly **z^j(1+z)^j**. Directly, M₁ M₀² has trace-powers (1+z)^j: its second row and third column vanish and its only effective diagonal slot is the first. Equivalently only length-three disjoint rods can start at those occupied sites. Each independent choice to expand a point is a genuine full representative. Thus middle-weight fibres can contain binom(j,floor(j/2)) raw words with exactly the same address. Large ambiguity appears in one explicit family, not merely on average.

There is a useful literal Collatz interpretation via THM-4592: on the finite rational return quotient, k-point sums normalize to period-n parity words with at most k odd positions (stating the smaller-weight half). This says neither that the raw digits constitute legal Collatz itineraries nor that any given positive integer returns. Likewise 21 and 35 here are counts of pair/triple inputs at period seven, not Hamilton-path values or evidence of either of the Chan–Pak exceptions.

Run node audit.js. Direct integer-lattice enumeration covers 1,048,551 nonfull masks for n=3 through 19. Independent trace comparison checks all 826 address polynomials through n=12, including every zero fibre. It also checks the triple-collision formula and the full binomial fibres in the displayed ranges.
