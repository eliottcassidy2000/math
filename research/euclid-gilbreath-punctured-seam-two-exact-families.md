# Mixed even/odd Pascal seams: two exact families
This is the optimistic unit-charge seam of the [near-dyadic path decoder](https://github.com/eliottcassidy2000/math/blob/f472b8980465f5c4a9b3510b0f8889d7988e38c6/research/euclid-gilbreath-near-dyadic-distance-path-syndrome.md), under its repeated-seam hypotheses s ≥ c, M ≥ 2P. Neither source parity nor actual prime ancestry is being optimized here. In particular this does not extend [the 2,806-append certificate](https://github.com/eliottcassidy2000/math/blob/f5f3ae0a9ea67afeba6e922e6e21fdf3ce4680da/research/cauchy-gilbreath-2806-terminal-gaps-two-cap-overlap.md).

Write K=P−c. The free signatures are the consecutive block for which at least one physical path is even. After cyclically rotating that block out, L consecutive charged signatures remain. Removing the free coordinates from the Hamming metric is exactly puncturing the seam kernel C(P,c)=(1+X)^c in the cyclic binary length-P ring. Add the resulting ordinary covering radius to the balanced physical path sum.

## Two whole windows of parameter families

Let b be a power of two dividing P. When K=b or K=b−1 (with b≥2 in the latter case), assign the L surviving coordinates to classes mod b. Let m_i be their sizes and B=Σ floor(m_i/2). The exact seam surcharge is

- B if K=b;
- B+1 if K=b−1 and every m_i is odd, B otherwise.

Indeed (1+X)^(P−b)=1+X^b+⋯+X^(P−b), so the kernel is the repetition of a length-b word. For K=b that word is arbitrary; for K=b−1 it belongs to the ideal (1+X), hence has even parity. The first formula follows by taking the majority in each class; balancing each class attains it.

For the second formula an absent class can fix the underlying period's parity at no cost. Otherwise each class with size m_i has cheaper cost floor(m_i/2)−d_i and toggle cost (m_i mod 2)+2d_i. If there is an even class i, compare its toggle with any other class j: min(2d_i,1+2d_j)≤d_i+d_j for integer deficits. If all are odd, the cheapest toggle costs at most 1+d_i+d_j. Thus the parity correction never exceeds the claimed radius. Balanced classes attain B, and when all classes are odd their strict majorities can be chosen to have odd parity, attaining B+1. These arguments also establish the endpoint cases L=0 and L=P.

For a contiguous interval, all m_i are odd exactly when L is an odd multiple of b. Consequently the parity-constrained family has isolated one-unit spikes, not a penalty proportional to the number of distinct charged signatures. Example: P=16, c=13, b=4 gives surcharge 5 at L=12, versus 4 at L=11. At L=12 the neighboring unconstrained case c=12 has surcharge 4.

## General half-step reduction

For q=P/2 and c≤q, split a length-P word into (u,v). Membership in C(P,c) is equivalent to u+v∈C(q,c), using X^q≡1 modulo (1+X)^c. After rotating the charged interval to a suffix, the only constraints are on positions where both halves survive, a suffix of length max(0,L−q). Each required parity change on a surviving pair costs exactly one, not two. Thus the radius is exactly that of C(q,c) punctured to max(0,L−q) consecutive coordinates.

For c>q the halves instead agree and each belongs to C(q,c−q). If L≤q this reduces directly to the shorter punctured code; if L>q one must retain the costs of duplicated cells. The two formulas above handle such mixed costs across all L in their families.

Replay: generated every kernel word with (1+X)^c X^t for 0≤t<K, punctured to the last L coefficients, and ran multisource BFS in the L-dimensional binary cube. All 182 combinations with P in {2,4,8,16}, 1≤c<P, and the two family hypotheses matched.
