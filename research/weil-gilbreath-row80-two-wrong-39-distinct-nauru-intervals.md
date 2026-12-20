# Two wrong row-80 replies: 39 distinct adaptive intervals via a cubic cover

The full [row-80 linked 47-wheel fixture](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md) can be certified against **two silent wrong interval bits in at most 39 distinct adaptive attempts**. Compare 60 fixed intervals, the [49-attempt distinct adaptive upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/f6088cf9e90a36d5e78cab24556782669211d716/abstract-concepts/gilbreath-row80-circulant-fresh-chord-many-lies.md), and [38 attempts if rereads are allowed](https://github.com/eliottcassidy2000/math/blob/beaab9154c56e06369a185e6e0c1aa976f746f07/research/heraclitus-gilbreath-row80-adaptive-reread-sharp-six-lies.md). Thus the distinct budget is in **[38,39]**, not claimed sharp at 39. No external neutral cut or extra prime is needed.

## Cubic cover with only singleton and adjacent-pair small cuts

Keep Hadamard's 24 signed ranks. Index them in the published order by the vertices of the explicit cubic graph with edges (indices mod 12):

- outer cycle: i to i+1;
- spokes: i to 12+i;
- inner cycle: 12+i to 12+(i+5).

This is the generalized Petersen graph GP(12,5). It is triangle-free. Up to interchanging sides of a cut, its cuts of size at most four are exactly the 24 singleton cuts of size three and the 36 adjacent-pair cuts of size four. The code below verifies this by a Gray-code scan across all 8,388,607 proper nonempty sides excluding vertex 23: one new bit per step updates the cut by its changed incidences. This rigid low-cut structure is the needed feature, not just having three neighbors or being connected. The cubic antipodal circulant, for example, has additional four-edge cuts spanning several rungs.

Any bad seed gives a nonconstant coloring mod 3 on the verified marks. An edge reports a mismatch exactly when its two colors differ. If there are three colors, the boundary of each color has at least three edges, so there are at least five genuine mismatches. Accordingly, any bad coloring with at most four genuine mismatches is two-color, with minority side a singleton or an adjacent pair.

## 36 initial probes; at most three fresh ones

Read the whole cubic graph once. Actual input gives all agreeing bits before corruption. Let m be the number of reported disagreements.

* **m=0:** accept; every bad tape has at least three genuine disagreements.
* **m≥3:** reject; the actual tape cannot produce that transcript with two wrong replies.
* **m=1:** any still-possible bad tape is a singleton coloring on one endpoint of the reported edge, and has spent both lies. A fresh nonedge interval at one endpoint, with its other end outside the reported pair, detects exactly that singleton among the two candidates. Probe the first endpoint this way. If the answer disagrees, use a second distinct fresh nonedge at that endpoint: two disagreements reject, and an agreement rules out both bad candidates. If it agrees, only the other endpoint remains possible; use up to two fresh nonedges there and reject only if they both disagree. This is at most three fresh probes and tolerates the one lie the actual tape might still have.
* **m=2, edges meet at u:** the actual tape has already spent two lies. A surviving bad singleton can only be u and can have one lie left. For an adjacent-pair bad coloring, both reported edges must truly cross the cut, using up its two lies. Its pair must contain u: the alternative pair of the two other endpoints is not adjacent by triangle-freeness. Two fresh nonedges out of u detect all these possibilities; any disagreement rejects.
* **m=2, edges disjoint:** a singleton cannot produce the two reported edges within two lies. A surviving adjacent pair contains one endpoint of each edge and has used up both lies. Take a vertex outside the four endpoints nonadjacent to both endpoints of the first edge. Probe from those two endpoints to that vertex. One must disagree on every surviving bad tape, and neither can disagree on the actual tape.

All auxiliary edges are nonedges of the initial graph, so no interval is reread. The candidate reduction uses only the signed-cut cover and never reconstructs the raw tape.

## Low-cut replay
```js
function census(N,E){
const adj=Array(N).fill(0);for(const [i,j]of E){adj[i]|=1<<j;adj[j]|=1<<i;}
const pc=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const by={},ex={};let cut=0,prev=0,size=0,tri=0;
for(const [u,v] of E)tri+=pc(adj[u]&adj[v]);tri/=3;
for(let j=1;j<(1<<(N-1));j++){
 const h=j^(j>>1),d=h^prev,i=31-Math.clz32(d),a=pc(adj[i]&prev);
 if(h&d){cut+=3-2*a;size++;}else{cut-=3-2*a;size--;}
 if(cut<=4){let k=cut+":"+Math.min(size,N-size);by[k]=(by[k]||0)+1; if(!ex[k])ex[k]=Array.from({length:N},(_,i)=>i).filter(i=>h>>i&1);}
 prev=h;
}
return {by,ex,tri};
}
const E=[];
for(let i=0;i<12;i++)E.push([i,(i+1)%12],[i,i+12],[12+i,12+((i+5)%12)]);
const x=census(24,E);
if(x.tri||x.by['3:1']!==24||x.by['4:2']!==36||Object.keys(x.by).length!==2)
 throw Error('unexpected cubic low-cut table');
```

This gives a finite readout strategy, not a statement about consecutive-prime adjacency or the Gilbreath conjecture.
