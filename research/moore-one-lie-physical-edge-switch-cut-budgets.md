# One wrong edge read: from cyclic cuts to cubic Moore graphs

This is the **dual observation direction**, not a replay of the [star-first two-mark theorem](https://github.com/eliottcassidy2000/math/blob/c6f6a64bb1d33220a6264dd26953067284f6bd99/research/moore-cycle-to-petersen-one-fault-cut-checks.md). There, hidden marks are on edges and queries pool them. Here, the hidden marks label **vertices** and each query reads **one physical edge**. No pooling or reread. We distinguish the empty cut from any nonempty cut, without reconstructing its shore. This lets us keep the earlier one-lie, decision-only constraint while replacing private bands by actual common edges.

Fix a reference orientation on any graph X. A hidden vertex bit x(v) switches the reference orientation across the cut; the read on uv is x(u) XOR x(v). Thus the same read belongs to the singleton hypotheses at both endpoints. On complete X these are literal switching comparisons between tournaments on named vertices. On sparse X they are only the named physical comparisons of that graph; adding free comparisons invalidates the result. See [marked switching lifts](https://github.com/eliottcassidy2000/abstract-structures/commit/e10e86c66d47ef77caeee65a33aa5db4a2f76144), [the rank-one K5 decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/526929a21a7bd5a187aabadfc2df32685b2ba91c), and [conflicting partitions on the Petersen edges](https://github.com/eliottcassidy2000/abstract-structures/commit/479785c4a166cf77caeee65a33aa5db4a2f76144). We do not assume a global switching quotient realizes Collatz trajectories.

| Carrier | Fixed | Feedback | Empty all-zero branch of the exhibited reader |
|---|---:|---:|---:|
| triangle or pentagon (in fact any cycle) | impossible | impossible | — |
| tetrahedron K4 | 6 | 6 | 5 |
| K5 (complete tournament comparison carrier) | 8 | 7 | 6 |
| cube | 12 | 10 | 9 |
| octahedron | 9 | 8 | 7 |
| Petersen (cubic Moore graph; antipodal dodecahedral quotient) | 15 | 12 | 11 |

## Why the costs are connectivity, not just degree

For a connected graph let a_k be the smallest number of edges in a k-edge-connected spanning subgraph (infinite if none). With t wrong answers the fixed budget is exactly a_(2t+1): two Hamming balls of radius t, centered on zero and a restricted cut word, meet iff that cut contains at most 2t chosen edges. If the full graph has such a cut then feedback also cannot work, since the adversary can commit ahead of time to an overlapping full word.

With feedback and t≥1, the all-zero transcript must acquire a_(t+1) edges at minimum. There is a strictly stronger lower bound on the worst transcript: **a_(t+1)+1**. Just before the last query on the all-zero route there is a cut hit at most t times. Just afterwards every cut is hit at least t+1 times, so this particular cut is hit exactly t+1 times, one hit being the new edge. Change just that final reply to a one. Zero is still consistent (one lie), and the cut is still consistent (t lies), so a further query is necessary. The argument applies to the decision problem, not just recovery.

For t=1 a cubic carrier that is 3-edge-connected must read every edge in a fixed bank: omitting any edge leaves a singleton cut with at most two hits. A degree-two carrier cannot tolerate even one lie with its full edge bank. Thus replacing three sides by five sides alone cannot improve the fault threshold. The degree jump really is needed in the cycle-to-cubic comparison. In the Petersen graph, the only cuts of size three are singleton cuts: take the smaller shore of size k. For 2≤k≤4 it spans a forest by girth five, giving at least k+2 boundary edges. At k=5 it has at most five internal edges, giving at least five boundary edges. The Petersen graph has no Hamilton cycle: a spanning cycle would use two or four spokes. Two spokes would require their outer indices adjacent both on the rim and on the pentagram, impossible. With four spokes, rotate the omitted spoke to index zero. The two forced edges incident to vertex zero and the edge joining the remaining active endpoints in each shore produce two disjoint cycles. Thus no 10-edge connected bridgeless spanning subgraph exists, since with 10 edges and minimum degree two it would be a Hamilton cycle. The feedback lower bound is therefore 12.

## Which overlap matters after the first 1?

For queried edges M and exactly one observed one at e, ambiguity remains precisely when there is either a cut missing M entirely or a cut containing e with at most two hits in M. All other cuts disagree in at least two replies. Thus what must be retained after a one is **global connectivity plus local edge connectivity ≥3 between the endpoints of e**, not the whole original shore. A second observed one decides nonempty. This is a different reuse mechanism from an all-rival shared-core flag: the edge that fired names the pair of endpoints that must now be separated by no cut of size ≤2. The zero branch keeps global two-edge connectivity; the conditional branch promotes just one named edge.

The replay below tries each remaining edge at each ambiguous state. With all-zero state Z, the two successors are Z and a state named by the newly observed one. With a named-one state, the second-one successor is terminal, so only the zero continuation needs optimization. For the Petersen upper certificate, the all-zero policy asks edges 0,1,2,3,4,5,6,9,8,13,10 in the printed order. As each first one occurs it uses at most another 10,9,8,7,6,5,5,4,3,2,1 reads, respectively. The code gives the branch decoder. Indices are zero-based. A cost of 99 or 100 below is just an impossible-instance sentinel.

```js
const solve = (n,E)=>{
 const L=E.length, M=1<<L,C=[]; for(let s=1;s<1<<(n-1);s++) C.push(E.reduce((b,[u,v],i)=>b|((((s>>u)^(s>>v))&1)<<i),0));
 let pc=new Uint8Array(M);for(let i=1;i<M;i++)pc[i]=pc[i>>1]+(i&1);
 let z=new Uint8Array(M),one=new Uint32Array(M),f=100;
 for(let m=0;m<M;m++){let d=99;for(let c of C){let a=c&m,k=pc[a];d=Math.min(d,k);if(!k)one[m]=m;else if(k<=2)one[m]|=a;} z[m]=d<=1;if(d>=3)f=Math.min(f,pc[m]);}
 const D0=new Uint8Array(M), D1=Array.from({length:L},()=>new Uint8Array(M)), moves=new Int8Array(M).fill(-1);
 for(let m=M-1;m>=0;m--){for(let j=0;j<L;j++)if(one[m]>>j&1){let b=99;for(let i=0;i<L;i++)if(!(m>>i&1))b=Math.min(b,1+D1[j][m|1<<i]);D1[j][m]=b;}
 if(z[m]){let b=99;for(let i=0;i<L;i++)if(!(m>>i&1)){let a=m|1<<i,c=1+Math.max(D0[a],D1[i][a]);if(c<b){b=c;moves[m]=i;}}D0[m]=b;} }
 let m=0,seq=[],branches=[];while(z[m]&&moves[m]>=0){let i=moves[m];m|=1<<i;seq.push(i);branches.push(D1[i][m]);}
 return {n,E,f,feedback:D0[0],seq,branches, allzero:pc[m],distr:C.reduce((h,c)=>(h[pc[c]]=(h[pc[c]]||0)+1,h),{})};
};
const graph=(n,p)=>Array.from({length:n},(_,v)=>
  Array.from({length:v},(_,u)=>[u,v]).filter(([u,v])=>p(u,v))).flat();
const complete=n=>graph(n,()=>true);
const P=Array.from({length:5},(_,i)=>
  [[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
for(const [name,n,E,F,A] of [
 ["C3",3,complete(3),100,99], ["C5",5,graph(5,(u,v)=>[1,4].includes(v-u)),100,99],
 ["K4",4,complete(4),6,6], ["K5",5,complete(5),8,7],
 ["cube",8,graph(8,(u,v)=>[1,2,4].includes(u^v)),12,10],
 ["octahedron",6,graph(6,(u,v)=>(u>>1)!==(v>>1)),9,8],
 ["Petersen",10,P,15,12]]) {
 const r=solve(n,E);
 if(r.f!==F||r.feedback!==A)throw Error(JSON.stringify(r));
 console.log(name,r.f,r.feedback,r.allzero,r.seq,r.branches);
}
```

The computation has only one Boolean distinction between zero and nonzero and cannot certify Collatz descent. In particular the literal hidden-merger-scale result's alternatives are *two edge marks* with private raw bits. The input is changed here, on purpose: a vertex split in a cubic graph produces three changed physical reports even when the shore is a singleton, unlike a cycle's two boundary reports. To transfer the saving, one needs an arithmetic chart whose projected physical comparisons are literally shared cut edges, with the promise that a genuine arithmetic counterexample is a nontrivial cut. Merely computing a pooled parity from multiple table entries does not supply that chart.
