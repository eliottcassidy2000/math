# Two-child reciprocity squares on a fixed prime quotient

**2026-12-01.** This extends the [two-child parity selector](../prime_quotient_collatz_parity_capacity_20261201/README.md). The strong four-vertex tournament is the local move in **both** children. Two outputs are new: an exact 2-adic rectangle law, and a selector that lifts a Collatz parity word by moving the two children in lockstep. Quadratic reciprocity identifies the two readings of the rectangle at the first nonzero interaction bit.

## 1. One closing arc gives the local move

On four vertices take the forward transitive order \(0,1,2,3\) and reverse only \(0\to3\), retaining the path \(0\to1\to2\to3\). The reversal closes that path and creates both triangles \(0,1,3\) and \(0,2,3\). They intersect, so the [Grinberg–Stanley odd-cycle pack formula](https://arxiv.org/abs/2307.05569) gives the optional path-slot polynomial \(q^4+4q^2\), versus \(q^4\) before the flip. If left unchanged, the block is simply four singleton components in order. An optional triangle similarly replaces \(q^3\) by \(q^3+2q\).

Fix a tournament \(Q\) with distinct labeled children \(x,y\) and fixed widths \(K,L\). The first payload has \(t\) four-blocks flipped and an optional triangle \(b\in\{0,1\}\); the second has \(u\) four-blocks flipped. All these components are ordered, with singleton padding. Thus their polynomials are
\[
 P(q)=q^K(1+2/q^2)^b(1+4/q^2)^t,\qquad
 R(q)=q^L(1+4/q^2)^u.
\]
Write \(F_b(t,u)\) for the Hamiltonian count. The host is fixed except for internal orientations; when \(Q\) is prime with at least three vertices, it remains the top prime quotient. The exterior count is a bilinear functional of \(P,R\): compress each maximal stay in a child to one visit, and count nonempty path-slot assignments in that child by inclusion–exclusion. In particular, with the same widths there are physical single-arc edits for the individual unit moves.

## 2. The mixed response is odd after exact normalization

For positive strides \(a,c\) with all four corners physical, define
\[
 D=F_b(t+a,u+c)-F_b(t+a,u)-F_b(t,u+c)+F_b(t,u).
\]
Then
\[
 v_2(D)=4+v_2(a)+v_2(c).
\]
Indeed bilinearity replaces each profile by its difference. In the first difference, multiplied by the current payload, the leading term of \((1+4/q^2)^a-1\) is \(4a/q^2\); every higher term has strictly greater valuation because \(v_2\binom aj\ge v_2(a)-v_2(j)\) and \(2j-v_2(j)\ge3\) for \(j\ge2\). The same holds in the second difference. The leading product is \(16ac\) times the Hamiltonian count with two singleton sites removed from each **current** payload, hence times an odd number. The padding required for a positive stride already supplies these sites. The other terms vanish at the next bit. In fact every term of the difference expansion gives a positive count times a nonnegative coefficient.

On the prime five-board \((20,1,2,7,14)\) (out-neighbor masks) mark 0 and 2. At widths 4 and 4, with no triangle option, the four counts in order \(00,10,01,11\) are \(2447,3403,4603,6503\). The mixed response is \(944=16\cdot59\), checked independently by Hamiltonian subset DP on the actual eleven vertices. The 16 is a product of two local factors of 4; it is not a special numerical property of this quotient.

### Eisenstein's cut

Assign each unit cell \((i-1,j-1)\) the sign \((-1)^{D/16}\), where \(D\) is its mixed response: every cell contributes \(-1\). For distinct odd primes \(p,q\), take the rectangle of \((p-1)/2\) by \((q-1)/2\) cells and cut it by \(jp=iq\), with \(1\le i\le(p-1)/2,\;1\le j\le(q-1)/2\). No lattice index lies on the cut. The product of the cell signs below is \((q/p)\), and the product above is \((p/q)\), by the [Eisenstein floor-sum form of Gauss's lemma](https://crypto.stanford.edu/pbc/notes/numbertheory/quadrecip.html). Their product is the full rectangle sign. Telescoping gives that same sign from just its four tournament corners, since the valuation theorem gives \(D/16\equiv (p-1)(q-1)/4\bmod2\).

For the earlier \(\{2,3,11\}\) theme, the \(3,11\) rectangle is \(1\times5\), with a \(3:2\) cut, yielding \((11/3)=-1\), \((3/11)=+1\). Here 2 is the valuation prime, not an odd side of the grid. For \((7,11)\) the cut is \(8:7\). This is a realization of the reciprocity sign by actual Hamiltonian responses. The cut uses the primes as input; neither individual symbol nor their arithmetic distribution follows from an unmarked tournament count.

## 3. Lockstep inverse

Fix an offset \(e\in\{0,1\}\) and move on \((t+e,t)\). For a positive stride \(h\) between physical points with at least two singleton sites left at the two endpoints,
\[
 v_2\big(F_b(t+e+h,t+h)-F_b(t+e,t)\big)=3+v_2(h).
\]
Let \(s=v_2(h)\) and compute modulo \(2^{s+4}\). The mixed term vanishes by the rectangle law. The two first-order terms sum to \(4h(U+V)\) with \(U,V\) the counts after shortening just one of the two current singleton tails by two. They are congruent modulo 4: reduce the input polynomials modulo 4 at every nonnegative integer evaluation, erase the factors \(1+4/q^2\) in expanded form, and use \(j^v\equiv j^{v-2}\bmod4\) for \(v\ge4\). This works also with the triangle option, since its \(2q^{K-2}\) term only needs invariance modulo 2 under shortening. With the stipulated padding and a positive stride all exponents in this comparison are positive and the even-\(j\) main terms have exponent at least two. Thus \(U+V\equiv2\bmod4\). The two second-order terms have the same coefficient \(16\binom h2\) times odd counts, so together vanish modulo \(2^{s+4}\) (if \(h=1\) there are none). For \(j\ge3\), \(2j-v_2(j)\ge4\). This proves the valuation.

For depth \(m\ge3\), take both widths \(2^m+4\) and use \(0\le t<2^{m-3}\). Choose \(b\) by the class mod 4 (a triangle toggle changes it by twice an odd count), and \(e\) by the class mod 8 (a single four-block on the first child changes the count by four times an odd number). Within that class, lockstep \(t\) bijects with the residues: to select bit \(s+3\), either leave \(t\) alone or add \(2^s\) to **both** children. So every odd depth-\(m\) residue and hence every odd-start prefix of the divided Collatz map occurs once in this domain. The two children take all subsequent steps together after the initial offset.

### Absolute-height boundary

For the concrete five-board the compressed-word coefficients with visits \((1,2)\) and \((2,1)\) are both positive (3 and 10, respectively). Nonnegative monomial coefficients in both profiles show that \(F_b(t,u)\) is at least the height of the all-chain payloads of its widths. The two visit types then give \(F_b(t,u)\ge\max(2^K-2,2^L-2)\) because a chain has \(2^K-2\) ordered two-slot covers at width \(K\), and has one one-slot cover. Hence up to absolute height \(X\), both widths are \(O(\log X)\) and so are \(t,u\). Even with both widths freely chosen, this fixed family supplies only \(O((\log X)^4)\) absolute values. The modular inverse is therefore not a Chan–Pak inverse. The mixed response is where information first appears about both local edits at once, but the first such bit is universal; the quotient-specific information is in the higher bits and absolute magnitude.

Run `node replay.js` to check the four explicit boards, all rectangles in a \(16\times16\) grid of parameter points, primes through 31, and the lockstep selector through depth eight.

## 4. A rather smaller locked selector, from another pair of marks

The same five-board has a genuinely different exterior readout at marks 1 and 3. The compressed-word counts at \((1,1),(2,1),(1,2),(2,2)\) are \(9,5,3,2\), and there are no higher visit counts. Writing \(x=P(1),X=P(2),y=R(1),Y=R(2)\), substituting \(P(2)-2P(1)\) and \(R(2)-2R(1)\) for the required nonempty two-slot counts gives
\[
 H=xy+Xy-xY+2XY.
\]
The coefficient matrix in the two readings has determinant 3. In particular \(H\equiv xy\bmod2^m\) if each payload ends in at least \(m\) singleton components, since their ordered join contributes \(2^m\) to each second evaluation.

A chain window of length \(k+2\) with only its first-to-last arc reversed has \(H=1+2^k\) for \(k\ge1\). Its odd cycles all use the reversed arc; an odd cycle takes any odd subset of the \(k\) interior vertices in forward order. Thus the number of such cycles is \(2^{k-1}\), and no two are disjoint. Leave the window unflipped for \(H=1\).

Use one window with \(k=1\) and one with \(k=2\) in the first child for bits 1 and 2. For every \(j=3,\ldots,m-1\), put a \(k=j-1\) window in **each** child and toggle the pair together. As the two payloads are ordered joins, after padding the host reads the product of the chosen factors \(3,\;5,\;(1+2^{j-1})^2\). Each factor for bit \(j\) is \(1+2^j\bmod2^{j+1}\) and has no effect below bit \(j\). Process the bits in increasing order and each requested odd residue is obtained exactly once. This version uses \(m^2+3m-2\) vertices for \(m\ge3\): three unexpanded vertices, \(2m\) padding sites, seven sites for the two individual windows, and \(2\sum_{j=3}^{m-1}(j+1)\) sites for the paired windows. The entire board, including every window and padding site, is fixed in advance. This is an upper bound on the size of a modular witness, not on its absolute count.

The same pair of marks gives a particularly small literal example of the supplementary law for 2. Use one four-window and one singleton in each child. Direct subset DP gives \((2049,4005,4197,8217)\), or \((1,5,5,25)\bmod32\). Each closing-arc reversal alone changes \((2/H)\), since \((2/n)=(-1)^{(n^2-1)/8}\) for odd \(n\) (Jacobi symbol construction). Both reversals together preserve it, yet their mixed difference is \(2064=16\cdot129\). The symbol cancels, the Hamiltonian interaction does not. These additional marks and the idea of using longer closing-arc windows came from a parallel derivation; the quadratic-size locked version above combines it with the diagonal move.
