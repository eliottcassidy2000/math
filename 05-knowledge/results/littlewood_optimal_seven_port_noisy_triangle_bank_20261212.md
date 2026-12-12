# Twenty-one signed triangle reads suffice at seven ports, and are optimal

**Theorem.** A labeled seven-vertex tournament's Hamiltonian path count, and the path count on each named induced subset, can be recovered from **21 prescribed signed triangle circulations even if one answer is replaced arbitrarily**. No nonadaptive bank with fewer than 21 reads can guarantee the full count in this noise model. This removes the restriction that every probe must meet one of a fixed set of designated roots; compare [Euclid's optimum of 25 within the three-root model](https://github.com/eliottcassidy2000/abstract-structures/blob/c3974f33f907a8538e235180a13b2cdcc0e43c0e/mechanisms/euclid-optimal-noisy-signed-triangle-root-bank.md).

## An explicit bank and short certificate

Use vertices 0 through 6, and measure the triples in exactly this order:
```text
014 015 016 023 025 026 034 036 045 123 124
126 134 135 156 235 245 246 346 356 456
```
Every edge occurs three times. Write an orientation as an antisymmetric unit-sign vector \(A_{ij}\) and take the signed read \(A_{ij}+A_{jk}-A_{ik}\) for \(i<j<k\). A potential \(u_i-u_j\) is invisible in every triangle and can always be subtracted to normalize all edges touching 0 to zero. There are 15 remaining coordinates. Write \(M\) for the resulting integer \(21\times15\) measurement matrix.

Modulo 2, \(M\) has rank 15 and the following is a parity-check matrix for its image: list its columns as six-bit syndromes in decimal in the displayed triple order.
```text
46 33 15 20 3 23 12 24 34 21 42
63 4 17 48 1 2 40 8 16 32
```
These are distinct, nonzero, and contain all six unit syndromes. To verify \(HM=0\), xor the syndromes over the three selected triangles containing each of the 15 edges not meeting 0. To verify rank 15 for \(M\), the short bit elimination below suffices. Thus the image code contains no nonzero word supported on one or two positions. Removing any two rows leaves rank 15 modulo 2 and therefore also over the rationals. The mod-two reduction is a rank certificate for exact signed reads; reducing those raw odd-integer answers modulo 2 would not itself decode a tournament.

We can solve over the rationals allowing any one read to be discarded. Two candidates would agree outside the union of their error positions, at least 19 reads, which determine the normalized circulation vector. Hence every tolerance-one candidate has the **same complete signed triangle deck**.

```js
const T="014 015 016 023 025 026 034 036 045 123 124 126 134 135 156 235 245 246 346 356 456".split(" ");
const H=[46,33,15,20,3,23,12,24,34,21,42,63,4,17,48,1,2,40,8,16,32];
const E=[]; for(let i=1;i<7;i++)for(let j=i+1;j<7;j++)E.push(""+i+j);
const M=T.map(t=>E.reduce((b,e,i)=>t.includes(e[0])&&t.includes(e[1])?b+(1<<i):b,0));
for(let k=0;k<15;k++){
 let v=0; for(let j=0;j<21;j++)if(M[j]>>k&1)v^=H[j]; if(v)throw Error("syndrome");
}
const basis=[];
for(let x of M)while(x){const j=31-Math.clz32(x);if(basis[j])x^=basis[j];else{basis[j]=x;break;}}
if(basis.filter(Boolean).length!==15 || new Set(H).size!==21 || H.includes(0))throw Error("certificate");
```

## Why the deck suffices, and why the read count is sharp

If two tournaments have identical signed decks, their edge difference is a potential, by using the triangles through 0. Every pairwise potential difference is \(0\) or \(\pm2\), so a nonconstant potential has exactly two levels. The boards therefore differ by reversing all arcs of one complete directed cut, changing neither induced side. On any named induced subset, a Hamiltonian path has to visit the two nonempty shores consecutively in the only possible order. Swapping those two segments is a bijection between the path sets after cut reversal. This is the signed circulation mechanism of the [marked tournament decoder](https://github.com/eliottcassidy2000/math/blob/e72a854a032a94a654815b32d255fb798543c479/05-knowledge/results/hadamard_tournament_fold_probe_parity_20261212.md).

Conversely, for any designated edge choose a transitive order whose endpoints have exactly one vertex between them and flip that edge. The consecutive three-vertex block becomes a directed triangle; all other vertices still form a transitive prefix and suffix. The Hamiltonian path count goes from one to three, while only triangles containing the flipped edge change their answers. If the edge is measured at most twice, the two answer vectors admit one common corrupted vector with at most one error from either. Thus every edge must have at least three incident probes. Summing over edges gives at least \(3\binom72/3=21\) probes. The argument is for a fixed nonadaptive bank; it does not by itself prove an adaptive lower bound against one corrupted answer.

## Extension to larger boards

One may attach a new vertex to an already certified old bank by reading the triangles consisting of that vertex and the edges of a 3-edge-connected link graph on the old vertices. After deleting any two probes, the old triangle values still force an old potential. Extend the potential with an arbitrary value at the new vertex and subtract it. The remaining star-edge differences are equal along every retained link edge (this follows from its triangle relation). The retained link is connected, so the star differences are constant and can be absorbed by changing just the new potential. Thus the enlarged bank still has the same guarantee.

On an even old order \(m\), a cycle plus its antipodal matching has \(3m/2\) edges and is 3-edge-connected: a cut crossing only twice on the cycle separates an interval, and an antipodal edge crosses that cut. On odd \(m\), subdivide an edge of the preceding even graph and add an edge from the new subdivision vertex to a third old vertex. Cuts separating old vertices still cross at least three edges; the new singleton has degree three. This gives \(\lceil3m/2\rceil\) new triangles per vertex. Starting from the explicit seven-vertex bank gives the deterministic upper bound \(21+\sum_{m=7}^{n-1}\lceil3m/2\rceil\), with leading term \(3n^2/4\). The fixed-bank lower bound on any \(n\) is \(\binom n2\); equality at seven does not establish equality at larger orders.
