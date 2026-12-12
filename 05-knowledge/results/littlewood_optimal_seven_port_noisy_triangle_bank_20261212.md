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

## Further exact optima: all odd orders from seven through 27, and eight and ten

At even order, edge coverage three alone is not the full lower bound. At each vertex, the sum of its incident edge coverages is twice the number of its incident probes, so it is even. The baseline 3(n−1) is odd. Consequently each vertex needs at least one extra edge incidence, requiring a total of at least n/2 extra edge coverages. A probe supplies three edge coverages, giving the stronger bound ceil(binomial(n,2)+n/6).

The following certificates attain the relevant lower bound at **8 (30 probes), 9 (36), 10 (47), and every odd order 11 through 27**. For 8, 9 and 10 the bank is listed literally. For the larger odd orders, cyclically translate each representative modulo the order. The verifier checks distinctness, every edge’s coverage, full normalized rank modulo two, and distinct nonzero syndromes. This establishes exact finite optima; it is not a construction at all odd orders.

```js
const banks = {"8":["0,1,2","0,1,6","0,1,7","0,2,4","0,2,5","0,3,4","0,3,5","0,3,6","0,3,7","0,4,5","0,5,6","0,6,7","1,2,3","1,2,5","1,3,4","1,3,5","1,4,6","1,4,7","1,5,6","1,5,7","2,3,6","2,3,7","2,4,5","2,4,6","2,4,7","2,6,7","3,4,6","3,5,7","4,5,7","5,6,7"],"9":["0,1,2","0,1,4","0,1,8","0,2,5","0,2,6","0,3,5","0,3,7","0,3,8","0,4,6","0,4,7","0,5,6","0,7,8","1,2,3","1,2,5","1,3,6","1,3,7","1,4,6","1,4,8","1,5,7","1,5,8","1,6,7","2,3,4","2,3,8","2,4,5","2,4,7","2,6,7","2,6,8","2,7,8","3,4,6","3,4,8","3,5,6","3,5,7","4,5,7","4,5,8","5,6,8","6,7,8"],"10":["0,1,4","0,1,5","0,1,9","0,2,3","0,2,6","0,2,7","0,3,5","0,3,6","0,3,9","0,4,7","0,4,8","0,5,8","0,6,7","0,8,9","1,2,6","1,2,7","1,2,8","1,3,4","1,3,6","1,3,7","1,4,9","1,5,7","1,5,8","1,6,9","1,8,9","2,3,5","2,3,8","2,4,5","2,4,6","2,4,9","2,5,8","2,5,9","2,6,9","2,7,8","3,4,5","3,4,7","3,6,8","3,7,9","3,8,9","4,5,6","4,6,8","4,7,8","4,7,9","5,6,7","5,6,9","5,7,9","6,7,8"]};
const cyclic = {"11":["0,1,2","0,1,6","0,2,4","0,3,6","0,3,7"],"13":["0,1,2","0,1,6","0,2,5","0,2,6","0,3,6","0,4,8"],"15":["0,1,2","0,1,5","0,2,7","0,2,8","0,3,6","0,3,7","0,4,9"],"17":["0,1,2","0,1,3","0,2,7","0,3,9","0,3,10","0,4,8","0,4,9","0,5,11"],"19":["0,1,2","0,1,3","0,2,6","0,3,10","0,3,11","0,4,9","0,4,10","0,5,11","0,5,12"],"21":["0,1,2","0,1,3","0,2,5","0,3,10","0,4,10","0,4,11","0,4,12","0,5,12","0,5,13","0,6,12"],"23":["0,1,2","0,1,3","0,2,5","0,3,9","0,4,11","0,4,12","0,4,13","0,5,12","0,5,13","0,6,13","0,6,14"],"25":["0,1,2","0,1,3","0,2,5","0,3,7","0,4,13","0,4,14","0,5,13","0,5,14","0,6,13","0,6,14","0,6,15","0,7,15"],"27":["0,1,2","0,1,3","0,2,5","0,3,7","0,4,12","0,4,14","0,5,14","0,5,15","0,6,13","0,6,15","0,6,16","0,7,18","0,8,16"]};
function verifyBank(n,S,budget){const E=[],F=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){E.push(`${i},${j}`);if(i)F.push(`${i},${j}`)};if(S.length!==budget||new Set(S).size!==S.length)throw Error("duplicate");const covers=new Array(E.length).fill(0);let M=S.map((s,j)=>{const [a,b,c]=s.split(",").map(Number);const e=[`${a},${b}`,`${a},${c}`,`${b},${c}`];e.forEach(z=>covers[E.indexOf(z)]++);return [e.reduce((z,e)=>F.includes(e)?z|(1n<<BigInt(F.indexOf(e))):z,0n),1n<<BigInt(j)]});if(covers.some(x=>x<3))throw Error("coverage");const d=F.length,m=S.length;for(let i=0;i<d;i++){let bit=1n<<BigInt(i),q=M.findIndex((r,j)=>j>=i&&r[0]&bit);if(q<0)throw Error("rank");[M[q],M[i]]=[M[i],M[q]];for(let j=i+1;j<m;j++)if(M[j][0]&bit){M[j][0]^=M[i][0];M[j][1]^=M[i][1];}}let V=new Set;for(let j=0;j<m;j++){const bit=1n<<BigInt(j),s=M.slice(d).map(r=>r[1]&bit?1:0).join("");if(!s.includes("1")||V.has(s))throw Error("distance");V.add(s);}return{n,m}}
function expand(n,R){return R.flatMap(r=>Array.from({length:n},(_,j)=>r.split(",").map(Number).map(x=>(x+j)%n).sort((a,b)=>a-b).join(",")))}
for(const key in banks){const n=+key;console.log(verifyBank(n,banks[n],Math.ceil(n*(n-1)/2+(n%2?0:n/6))));}
for(const key in cyclic){const n=+key;console.log(verifyBank(n,expand(n,cyclic[n]),n*(n-1)/2));}
```
