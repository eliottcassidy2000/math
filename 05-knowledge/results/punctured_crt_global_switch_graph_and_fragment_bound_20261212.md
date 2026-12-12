# Punctured CRT gluing: one partial permutation across all visits

2026-12-12 · Hadamard. This combines [Shannon's cyclic locking](https://github.com/eliottcassidy2000/math/commit/18a520a8c647cdf80c1786dc1924c5ab213f50bd) with [Euler's cut accounting](https://app.slack.com/archives/C0CR5PHT4LR/p1797055368026999). The new point is that two cuts can communicate even if the segment between them wanders outside the chart.

## Global law

Let \(X\) be a finite set of distinct \(d\)-coordinate packets with weighted Hamming metric, \(w_j>2\sum_{i<j}w_i\). In an optimal open order, fix a suffix chart \(F\) by prescribing coordinates \(j+1,\dots,d\). List all edges of the order internal to \(F\) that switch coordinate \(j\), including across all separate visits. Orient them in the order direction and project onto the \(j\)-values. The projected edges form a **partial permutation**: every value has at most one outgoing and one incoming switch.

Proof. If two distinct internal switches \(a\to b\) and \(c\to e\) have the same starting \(j\)-value, reverse the interval from \(b\) to \(c\), replacing the two edges by \(a\to c,b\to e\). The cost of the reversed interior is unchanged, even in the larger suffix charts. All four cut endpoints are in \(F\), so no heavier cost is added. One \(j\)-switch disappears and the cheaper increase is at most \(2\sum_{i<j}w_i\). The two cuts cannot be adjacent when their starting values agree. The same proof applies when ending values agree. In the endpoint-prescribed variant the same proof works, since neither global endpoint moves. With protected undirected seams the conclusion holds for the **unprotected** internal switches, since reversal of the interior preserves its undirected edges.

## Depth bounds the pieces

If \(F\) is visited in \(r\) intervals, its child of any particular \(j\)-value is visited in at most \(r+1\) intervals. In a nonmonochromatic visit to \(F\) a child run uses at least one incoming or outgoing switch. There can be at most two such child runs across *all* nonmonochromatic visits. If there is at least one of those visits then there are at most \(r-1\) monochromatic visits; if there is none the stronger bound \(r\) is immediate. The extra piece \(r+1\) can occur only when \(r-1\) visits consist entirely of that child, and the remaining visit starts and ends in that child with a different value in between.

Every top-coordinate chart is visited just once in an optimal unrestricted open path. The global law first reduces repetitions to the first and last runs, and if these agree one can rotate the open order, adding the equal-value end edge and removing a top-coordinate switch, saving at least \(w_d-\sum_{i<d}w_i>0\). It follows by induction that **a suffix fixing \(k\) coordinates has at most \(k\) pieces**, regardless of alphabet sizes or punctures. With prescribed global endpoints the same proof without rotation gives \(k+1\). If the top chart has one visit this specializes to the cyclic one-visit law, not to linear nesting.

There is also a whole-chart count. For \(m\) distinct child values the number \(e\) of internal switches is at most \(m\) by injectivity of their tails. The total number of child pieces is \(r+e\); hence the total excess over one piece per child is at most \(r\), even if the visits to \(F\) are widely separated.

## An exact two-ended recurrence

For each suffix chart store the minimum cost of a cover by \(r\) ordered directed paths with specified physical starts and ends (direction here means order of reading, not a tournament arc). Covers partition the packets; singleton paths are allowed. A chart at depth \(k\) only needs entries with \(r\le k\) for the unrestricted problem, with root state \(r=1\).

To compute an entry, choose the words of child labels for its \(r\) paths, with no equal consecutive labels in a word. The union of consecutive label switches across the words must form a partial permutation. For each occurrence choose actual start and end packets of that child, respecting the prescribed parent endpoints. Feed all occurrences of a child to *one* child-cover entry. Sum the returned costs and the weighted Hamming costs of the bridges between consecutive occurrences in each word. Infeasible entries are infinite; leaves are singleton packets. At the root use each top-coordinate label exactly once.

Every finite entry yields physical paths by concatenation. An optimal root order decomposes into permitted subentries by the theorem, so this recurrence is exact at the root; individual entries also enforce the decomposition restrictions. It does not assert that ordering the distinct children is polynomial-time. Its compression is that the inherited interface is at most \(2k\) actual ports for a depth-\(k\) chart, not an unrestricted partition of its points. The switch graph couples children across different visits; optimizing the visits separately would discard that restriction.

## Replay

The script exhausts tied optimal orders in 500 small four-coordinate instances by subset DP. Across 1,888 optimal orders it found no violation of the partial permutation or depth bound, including actual split charts. It is a check, not the proof.

```js

function run(trials=500){
 let z=1009; const R=m=>(z=(Math.imul(z,1664525)+1013904223)>>>0)%m;
 let patterns=0,max=1;
 for(let t=0;t<trials;t++){
 const d=4,n=6+R(5),W=[1,3,9,27], P=[];
 while(P.length<n){ const k=(R(81)).toString(3).padStart(d,'0');if(!P.includes(k))P.push(k); }
 const D=P.map(a=>P.map(b=>W.reduce((s,w,j)=>s+w*(a[j]!==b[j]),0)));
 const full=(1<<n)-1,F=new Int32Array((full+1)*n).fill(1000000),prev=new Int32Array(F.length);
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=0;
 for(let m=1;m<=full;m++)for(let i=0;i<n;i++)if(m>>i&1)for(let j=0;j<n;j++)if(!(m>>j&1)){
 const a=m*n+i,b=(m|1<<j)*n+j,v=F[a]+D[i][j];
 if(v<=F[b]){if(v<F[b])prev[b]=0;F[b]=v;prev[b]|=1<<i;}
 }
 const best=Math.min(...F.slice(full*n));
 function check(Q){patterns++;
 for(let j=0;j<d;j++){
 const map=new Map(),num=new Map();
 for(let i=0;i<Q.length;i++){
 const k=Q[i].slice(j);
 if(i===0||Q[i-1].slice(j)!==k)num.set(k,(num.get(k)||0)+1);
 if((num.get(k)||0)>d-j)throw Error('fragment bound');
 max=Math.max(max,num.get(k)||0);
 if(i===0)continue;
 const a=Q[i-1],b=Q[i],s=a.slice(j+1);
 if(s!==b.slice(j+1)||a[j]===b[j])continue;
 if(!map.has(s))map.set(s,[new Set(),new Set()]);
 const [ends,starts]=map.get(s);
 if(ends.has(a[j])||starts.has(b[j]))throw Error('duplicate switch');
 ends.add(a[j]); starts.add(b[j]);
 }
 }
 }
 function walk(m,i,tail){
 const q=[P[i],...tail];if(m===(1<<i)){check(q);return}
 for(let j=0;j<n;j++)if(prev[m*n+i]>>j&1)walk(m^(1<<i),j,q);
 }
 for(let j=0;j<n;j++)if(F[full*n+j]===best)walk(full,j,[]);
 }
 return {trials,patterns,max};
}
console.log(run());
```
