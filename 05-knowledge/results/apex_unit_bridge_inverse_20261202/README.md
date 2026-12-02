# An exact inverse for apex-row +2 bridges

This widens [the fixed-core bilateral padding](../one_arc_fixed_gain_unit_bridges_20261202/README.md). Instead of assuming a fixed core and balancing two flanks, solve the balance first and reconstruct the whole board from the requested height. The family with two protected two-arc responses has sixteen times as many starting heights asymptotically as the fixed-core family. The stronger conclusion is a sharp square-root obstruction for this architecture, even with no protection requirement.

## The two binary integers

Take a transitive spine with one apex, whose arrow to site i is encoded by a bit x_i. Keep the first bit 1 and final bit 0 so there is exactly one Hamiltonian cycle. Consider an interior apex arc at p, reversed from 1 to 0. This orientation is without loss when classifying heights for positive gain: reverse the spine and complement the bits (take the converse and relabel) if the original flip goes 0 to 1. Write U for the left bits as an integer, farthest from p first, and V for the complemented right bits with the farthest from p first. Both are positive and have no leading zeros. The board is exactly the digits of U, followed by 1, followed by the reverse complement of the digits of V.

Use \(w(1)=2,\ w(d)=2^{d-1}\) for \(d\ge2\), and write \(F(U)\) for the corresponding weighted inversion count (ones before zeros) of the binary word of U. By [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), the whole Hamiltonian-path count is one plus its weighted inversions: every odd cycle shares the apex, and the edge endpoints and an even subset of the intervening spine vertices determine it. In this decomposition, the inversions crossing p but not meeting it have weight \(2UV\); their distances are at least two and the powers of two factor. Inversions meeting p contribute \(V+(V\bmod2)\) before the reversal and \(U+(U\bmod2)\) afterward. Thus the gain is exactly
\[
2\big(\lceil U/2\rceil-\lceil V/2\rceil\big).
\]
Consequently **every +2 bridge on a closing-endpoint apex row**, without any protected-gain assumptions, has
\[
 V=2k-e,\qquad U=2k+2-f,\qquad k\ge1,\quad e,f\in\{0,1\}.
\]
Its lower height is
\[
 h(k,e,f)=1+F(U)+F(V)+2UV+2k.
\]

The recursion \(F(0)=0,\ F(2n+1)=F(n),\ F(2n)=F(n)+n+(n\bmod2)\) follows by appending a digit. In particular \(0\le F(n)\le n\): the even recursion is immediate when n is even, and when n is odd one uses \(F(n)\le(n-1)/2\) from the odd recursion. It follows that
\[
8k^2 < h(k,e,f)\le 8k^2+14k+3 < 8(k+1)^2.
\]
In particular for a **prescribed** lower height h the only possible parameter is \(k=\lfloor\sqrt{h/8}\rfloor\). Check just four alternatives, using the digit recursion, rather than trying arbitrary spines. If none matches, no +2 flip at that lower height exists in this class. At most \(4\sqrt{X/8}+O(1)\) lower heights up to X are possible in the architecture, regardless of the sizes or positions of any protected moves.

In fact this unprotected bound holds even without the two closing bits. Leading zeros of either binary word contribute no inversions and no cross weight, so the same formulas apply with U or V possibly zero. The only new case is V=0, where U is 1 or 2 and the two lower heights are 1 and 3. Thus sacrificing the unique cycle still cannot make apex-row +2 flips cover a positive fraction of the odd targets.

## Exactly which pairs support two protected moves

Now require two disjoint two-contact XOR moves A,B, each with nonzero gain. Their supports are disjoint **from each other**, not from the unit reversal C. Require that each gain be independent of applying either other move first, with C always gaining +2. This is an equality on the eight boards; intermediate arcs in bundled moves are not constrained.

If both A,B miss p, each must be a swap of opposite bits at positions of equal weight from p. The pairs are either mirror pairs or drawn from the four near offsets \(-2,-1,1,2\). Two mirror pairs of radii \(r<s\) have mixed magnitude \(2|w(s-r)-w(s+r)|>0\). In the mixed case with outer mirror radius \(s\ge3\), the function \(x\mapsto w(s+x)-w(s-x)\) is strictly increasing on the four near sites, so the mixed response cannot vanish. With both pairs near, the three matchings give mixed magnitudes 2,6,4. Thus at least one move must contain p.

Call that move A and write its other site as q. The signed C gain changes sign when A changes p; to preserve its physical +2 gain A must also change the slope at p by four. Since the other site changes that slope by exactly \(w(|q-p|)\), it must lie exactly three sites away and have initial bit 1. B must swap opposite bits at equal weights from p and also at equal weights from q, since its mixed effect with A otherwise survives. If \(q=p+3\), the only choice is the swap at offsets \(+1,+2\); if \(q=p-3\), it is the swap at offsets \(-1,-2\). Indeed a mirror pair of radius at least three not containing q has unequal weights from q, and among the four near sites only the two on q's side have equal weights from q (distances 1 and 2).

These local rules are sufficient as well: A reverses the orientation at p and changes the slope by four; B preserves that slope and has zero interaction with both sites of A. The count is quadratic in the apex bits, so checking these differences suffices on the whole eight-board cube, including the overlap of A and C. B has nonzero gain because moving a 1 earlier by an adjacent swap strictly increases the inversion count (the pair itself adds two and all other changes are nonnegative). For q on the right, let \(v=\lfloor V/8\rfloor\); the A gain is \(8U+4-v-(v\bmod2)>0\). For q on the left, let \(u=\lfloor U/8\rfloor\); the gain is \(u+(u\bmod2)-4-8V<0\). To derive these, flip q first, charge each site on the opposite flank with eight times its ordinary binary weight, and then apply the remaining −2 at p. On q's side beyond q the charged digit sum is \(v+(v\bmod2)\) on the right or \(u+(u\bmod2)\) on the left.

On the right the three local sites require \(V\bmod8\in\{1,2\}\); on the left they require \(U\bmod8\in\{5,6\}\). The site q must also be interior. On the right this requires V to have at least four digits; on the left U must have at least four. This excludes the first occurrences k=1,2. Therefore **all four alternatives are permitted exactly for \(k\ge5\) and \(k\equiv1,2\pmod4\)**, with q on the right in class 1 and left in class 2. This gives the constructive inverse:
1. Compute k from h by integer square root. Reject if k<5 or k is 0 or 3 modulo 4.
2. Try the four explicit lower counts and construct the digits and marked arcs for any match.
3. To test whether a value occurs as the upper neighbor of such a bridge, use h equal to that value minus two.

Without protection, the first two k give starts \(9,15,17,25\) and \(37,45,51,61\), including an unprotected \(61\to63\) bridge. With protection, the first two permissible k give distinct starts \(215,241,269\) and \(305,331,339,367\). The remaining two k classes cannot be recovered by sliding these same two-contact moves around this one-apex architecture.

## Count of distinct heights

The two middle heights in each band can coincide; the extremes are strict. In fact \(F(2n)-F(2n-1)>0\), since \(F(n-1)\le n-1\). For the two middle heights to tie requires \(D(k+1)-D(k)=4\), where \(D(n)=F(2n)-F(2n-1)\). Write \(E(n)=F(n)-F(n-1)\). The digit recursion gives \(E(2m)=E(m)+m+(m\bmod2)\), \(E(2m+1)=-m-(m\bmod2)\), and \(E(n)\ge-(n+1)/2\). For \(k=2m\ge2\), the difference of the two D values equals \(2-2m-2(m\bmod2)-E(m)<4\). For \(k=2m+1\), it equals \(2m+2+E(m+1)\), strictly greater than four for \(m\ge3\). Checking \(k=1,3,5\) leaves only \(k=5\), where height 241 occurs twice. Thus the number of distinct protected lower starts up to X is
\[
 2\sqrt{X/8}+O(1),
\]
sixteen times the fixed-core lower-start count \(\sqrt{X/512}+O(1)\). For unprotected apex-row +2 flips the sharp count is \(4\sqrt{X/8}+O(1)\). We have widened the family and can decide its membership at an absolute height, but its density is still zero. An all-target Chan–Pak argument cannot rely only on one apex, an increasing spine and an apex-row +2 flip, even if it drops the closing endpoints. A next architecture must allow flips outside the apex row, or a core where odd cycles need not all pass through one apex.

Replay: node replay.js checks the inverse and physical eight-board identity, audits the local characterization on small endpoint-fixed spines, and verifies sample heights independently by Hamiltonian subset DP.
