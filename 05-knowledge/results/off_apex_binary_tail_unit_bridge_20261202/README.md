# An off-apex +2 bridge with unrestricted binary tail

A follow-up to the [apex-row inverse and square-root obstruction](../apex_unit_bridge_inverse_20261202/README.md). Moving the baseline arc off the apex row gives an explicitly invertible new family, with three disjoint edit supports and one spanning cycle at all eight corners. It reaches infinitely many exact lower heights excluded by the old inverse. It does not give every odd target.

## Cut signature

Let D be the core off the apex a. Write Q for the set of vertices of D that beat a. Add a transitive tail to the left of D so that all tail vertices beat all core vertices of D, and read the apex-to-tail bits as an ordinary positive binary integer U. Its leading bit is one. For each nonempty subset S of D, let \(e(S)\) count spanning paths of S ending in Q, and write \(h(S)\) for all spanning paths of S (with \(h(\varnothing)=1\)). Put
\[
 L=\sum_{S\ne\varnothing}e(S)h(D\setminus S),\qquad
 O=\sum_{|S|\ {\rm odd}}e(S)h(D\setminus S).
\]
Write \(H_0\) for the core count with the apex and no tail. The [odd-cycle packing identity](https://arxiv.org/abs/2307.05569) gives
\[
 H(U)=H_0+h(D)F(U)+LU+(2O-L)(U\bmod2),
\]
where F is the same weighted binary inversion sum as in the earlier inverse. Packs with no cycle using the tail contribute \(H_0\). Packs using an apex cycle wholly in the tail contribute \(h(D)F(U)\). A crossing apex cycle starts with a 1 bit and must end in Q after a nonempty core path; the other core vertices contribute \(h(D\setminus S)\). For a starting bit with d≥1 later tail sites, there are \(2^{d-1}\) choices of the required parity, and the factor two from the packing identity gives \(L2^d\). For the final tail bit only odd-size S works and contributes 2O. This proves the formula. The spanning directed cycles of the padded tournament are in bijection with the Hamiltonian paths in D ending in Q: start at the apex, take the whole increasing tail, then the core, then close to the apex.

A core flip that changes \(H_0\) by two and leaves \(h(D),L,O\) unchanged therefore changes H(U) by two for every U. These conditions are also necessary if the change is uniformly two for all U including 0, since U=1,3 detect L and O and U=2 then detects h(D).

## A seven-vertex core and a disjoint protected cube

On six non-apex vertices 0,…,5 use outgoing masks (10,32,59,50,35,1); the apex has mask 51. The marked reversal 0→1 changes the first two masks to 8,33. Direct path counts give \(h(D)=9\) on both sides, \(H_0=15,17\), and exactly one Hamiltonian path in D ending in Q on each side. The cut sums by length are (12,4,3,4,3,1) and (10,2,4,6,4,1), so L=27 and O=18 in both. In particular the lower height is
\[
 P(U)=15+9F(U)+27U+9(U\bmod2).
\]

For two additional moves choose U starting 10010, with total digit length at least six. With zero-based indexing from the left, A toggles sites 1,4 from 00 to 11, and B swaps the 01 at sites 2,3 to 10. The distance between any A-site and B-site is 1 or 2. Their common inversion weight is two, so the sum of B's signed bit changes kills the mixed response. The other terms in P are linear in the bits. B increases U and F; A increases U by at least 18 and loses at most 12 in F (only from the earlier ones at positions 0 and 3). Both gains are therefore positive. Neither affects the leading bit or the core. All eight boards have unique spanning cycles, and all three edit supports are disjoint. For fixed U the entire cube is exactly \(P(U)+iG_A+jG_B+2k\).

At U=37 this gives **1149→1151**, with gains **396 and 144**. The old inverse cannot produce 1149: k=11 in the old bands, whose upper bound is \(8(12)^2-27=1125\). For an infinite direct exclusion take \(U=18\cdot4^j,\ j\ge1\), appending 2j zeros to each five-bit prefix. The four prefix inversion sums are 14,4,18,8 for 18,27,20,29. Appending r≥1 zeros to P gives \(F(P2^r)=F(P)+P(2^r-1)+(P\bmod2)\). Thus lower starts are \(648\cdot4^j-21\), with gains \(324\cdot4^j-162,\ 72\cdot4^j+18\). In the old inverse \(k=9\cdot2^j-1\), and its band upper bound \(8(k+1)^2-(2k+5)\) is strictly below the new start. This proves strict enlargement, though not an increase in the proven asymptotic exponent.

When the free suffix begins 10, the signed Collatz fork survives. In detail write U=18M+b with M the suffix radix, and D=M−1−rev(b) using the suffix width, c=D mod 2. Subtracting P at the four prefixes gives gains \(9(27M+9D+c-10)\) and \(18(3M+D+2)\). The leading suffix digits 10 give \(D\equiv2\pmod4\), so both gains are divisible by four. Each matched height differs by two, so the two-step positive rule uses slopes \(9/4\) and \(3/4\) on opposite boards, and the minus rule exchanges them. At U=74 this gives 2481→2483 with protected gains (1044,288).

## The prescribed-height inverse

Given h, require a nonnegative integer \(J=(h-15)/9\). Take a power of two \(B\ge\max(2,\sqrt J)\) with \(B=O(1+\sqrt J)\). Write U=pB+b, where b is a fixed-width binary suffix, leading zeros allowed. Let r be its fixed-width reversal and let c equal 1 if its leading bit is zero. The cross inversions between prefix and suffix contribute \(p(B-1-r)+c(p\bmod2)\); the second term corrects the distance-one weight. Therefore
\[
 Y=J-F(b)-3b-(b\bmod2) = ap+F(p)+c(p\bmod2),\quad a=4B-1-r.
\]
For nonnegative Y, check just \(p=\lfloor Y/a\rfloor\): \(0\le F(p)+c(p\bmod2)\le p\) by the digit recurrence, and the interval \([Y/(a+1),Y/a]\) has width <1 since \(a\ge3B\). Discard p if it does not solve the exact equation. Check the five-bit prefix and minimum length for the protected construction. Across all b the inverse uses \(O(1+\sqrt h)\) suffix candidates and \(O(\log h)\) elementary digit steps per candidate; subtract two first to test an upper height. There is no residue-only acceptance.

For positive density, this is still an incomplete route: all starts are 15 mod 18. A finite enumeration for U below \(2^{20}\) gives 62,366 distinct protected starts from 65,534 inputs; it is not an asymptotic density estimate. One can prove \(\Omega(\sqrt X)\) distinct starts below X: fix the five-bit prefix, choose r arbitrary bits, and append r+3 ones. Those ones preserve F and separate different U by \(2^{r+3}\), dominating the entire variation of F for the prefixes, while \(U=O(4^r)\).

## How far can the same cut template vary?

An exhaustive labelled census for six non-apex vertices finds **only one cut signature** of a two-unit core flip with a unique spanning cycle after padding: \((H_0,h(D),L,O)=(15,9,27,18)\), with positive orientation. There are 48 marked witnesses for a fixed two-element Q, not necessarily inequivalent; no others for fixed Q of any other size. By relabelling, one Q for each size is enough. Empty Q cannot close a spanning cycle, and full Q makes the unpadded apex a sink, so preserving h(D) would force zero gain. The other sizes use the replay's exhaustive inner-tournament and edge-flip census. Thus simply searching more seven-vertex cores inside this cut model will not widen the residue class. Larger cores or a different transfer across the cut are the next routes.

Replay: node replay.js independently checks paths and cycles for six full cubes, the cut sums and inverse, the finite height census, and the complete six-site core signature census.
