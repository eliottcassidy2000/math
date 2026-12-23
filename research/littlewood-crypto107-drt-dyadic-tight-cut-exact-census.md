# Exact all-order census of tight cuts in the dyadically doubled DRT tower

Ordered session 148/223; pinned crypto-notes manifest directory 000107 (manifest only). Independent tournament geometry. Extends 106's construction to a complete rigidity/census theorem, using 104's equality register.

Write a normalized skew Hadamard doubling as two copies i^+,i^- of every nonzero H index i, plus distinguished o (second block index0), excluding the global index0. For different original indices i,j:
i^+→j^+, i^+→j^-, i^-→j^+ all follow the original orientation i→j;
i^-→j^- follows the reverse. Each i^+ beats i^-, and o beats all plus copies but loses to all minus copies.

**Theorem.** In the iterated dyadic tower from order4 to order 2^L (DRT n=2^L-1), every tight A→B cut of nontrivial sizes a,b>=3 is exactly a lift from the previous order:
A={o} ∪ both copies of all vertices in A_0, B=plus copies of B_0,
where A_0→B_0 is tight in the old DRT. Consequently the exact number of oriented tight cuts of size (2^i-1,2^(L-i)-1), 1<=i<L-1, is 2^(L-i+1)-1. At i=L-1 (b=1), the count is separately n (one full inneighborhood per singleton sink); at i=1 the displayed formula already gives n.

## Proof of the one-step rigidity
Use the equality register from 104: at every outside vertex v∈U the signed sums satisfy S1_A(v)=+1, S1_B(v)=-1; the internal signed sums on each of A,B are zero. Let old matrix order be N, so (a+1)(b+1)=2N.

Case 1: o∈A. Then B consists of plus copies only. Let c be the cardinality of the projection of A\{o} to old indices. Projection A beats B in the old DRT, since both copies have the same arcs to distinct plus copies and an equal-index minus loses to plus. Thus (c+1)(b+1)<=N by the old spectral cut bound. But c>=(a-1)/2 by duplication, forcing equality throughout. Therefore both copies of every projected vertex occur, and the old cut is tight.

Case 2: o∈B. A consists of minus copies only. For any old index j not in A's projection, at most one of its two copies can belong to B, since arcs from any minus A vertex to the two copies are opposite. If neither belonged to B both would be outside, but their signed sums against A are opposite, contradicting the required value +1 for both. An old index of A cannot supply a plus B copy (equal index arc loses). Hence b=N-a. Combining (a+1)(b+1)=2N gives (a-1)(N-a-1)=0, impossible for a,b>=3.

Case 3: o∉A∪B. The equality register at o gives |A_plus|-|A_minus|=1, so |A_minus|=(a-1)/2. Similarly |B_minus|-|B_plus|=1. Since a,b>=3, doubling order dyadic forces a,b=2^j-1≡3 mod4. In particular |A_minus| is odd. There is some old index j whose two copies are both outside A∪B, because the number of occupied old indices is at most a+b and N-1-a-b=(ab-a-b-1)/2>0. At these two outside vertices the signed sums against A differ by exactly 2 times the sum of the signs H[j,i] over minus members of A. Both sums must equal +1; therefore that sum is zero, impossible with an odd number of ±1 terms. This excludes Case3.

This proves the claimed forced lift. Iterating until a=1 reaches an intermediate DRT of size 2^(L-i+1)-1, where each vertex gives exactly one tight singleton-source cut. For b=1 the direct singleton-sink count is n, since it is the entire inneighborhood; no need to apply the nontrivial rigidity. The forced lifts are injective and exhaust every nontrivial cut.

Exact finite checks at n15: 3→3 count7; n31: 3→7 count15; n63: 3→15 count31 and7→7 count15; n127: 3→31 count63 and7→15 count31. These agree with the proof; intersection search prunes a partial A as soon as its common outneighbor count drops below b. At127 the 7→15 search visited354094 retained partial sets.

Three roots: 3+1 / 7+1 tournament marked cuts, the old binary Sierpinski doubling and Mersenne rung, and Paley-versus-Hadamard signed Gram indistinguishability. This is a complete equality census in the specified doubled family, not an assertion about every DRT.
