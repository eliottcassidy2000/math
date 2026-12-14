# The parity fold for distance-four modular entry banks

The [distance-four modular budget](https://github.com/eliottcassidy2000/math/commit/ac6186a77ad06fa59ab52f4d58fb64bcf7d866b8) constructs optimum banks by subdividing a 4-edge-connected core. That connectivity is sufficient, not necessary. At every even order n≥8 with n≡2 or 4 modulo 6, there is a distinct-entry optimum whose **suppressed core has edge connectivity exactly two**. The new criterion below distinguishes harmless and fatal two- or three-edge cuts exactly, not only on the constructions.

Start from the [even-cut repair dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/43416094f7859631cd3cdf28f6608ab435dbb2ea/concepts/marked-binary-matrix-halves/mod2-even-cut-noisy-budget.md): on an intact mod-2 spectral fiber the mark distance is the minimum size of a proper nonempty even cut in the row-column probe graph. Do not substitute the balanced-cut dictionary for [integer spectra](https://github.com/eliottcassidy2000/math/commit/2ea7614d28adcf47d450433f4c16afcda3934c80). The expansion rule below also tracks parity on each contracted block, as in the recent modular lower bound, but here no relevant cuts are lost.

## Exact reduction

Take an even-order graph G obtained by subdividing a marked set M of edges of a loopless multigraph H once, leaving the other edges unchanged. Assume at least two subdivision vertices. Write c(A) for the cut size in H, b(A) for the number of its crossing edges in M, and p(A) for the parity of |A| plus the number of M-edges internal to A. Over nonempty proper old-vertex subsets A, the mark distance is exactly

    min(4, min_A [c(A) + 2·1_{b(A)=0 and p(A)=1}]).

For a fixed A every split subdivided edge contributes exactly one crossing, regardless of its midpoint's placement. It therefore gives a free bit of shore parity. Each nonsplit subdivided edge naturally puts its midpoint with its endpoints and contributes zero; putting the midpoint opposite costs two. With no split subdivided edge the natural shore has parity p(A), and changing it costs exactly two. For the two old-vertex choices A=∅ and A=V(H), use complementation to consider only an even nonempty set of midpoints. Two suffice and cost four, and fewer cannot qualify. This proves the formula including its attainment; parallel core edges are counted separately.

In particular, at distance four, all core cuts of size at most one fail. A core cut of size two or three is allowed precisely when it crosses **no** marked edge and its naturally expanded shore is odd. Equivalently, to screen the small cuts, keep the components of (V(H),M), each tagged by its vertex count plus its internal marked-edge count modulo two. Any small cut splitting a component fails, while a small cut between complete components is tested by the sum of their tags. This applies whenever the degree-two vertices of a probe graph are independent and suppression produces no loops.

## Two-link optimums

Use two groups of a and a+1 high vertices, with a doubled cycle in each group. The doubled 2-cycle means four parallel edges. Mark every internal edge for subdivision, putting each midpoint on the opposite row-column shore from its endpoints. Add two unsubdivided links from distinct left vertices to distinct right vertices.

* For n=3a+2 even, add one internal edge on the left before subdivision. The high groups have 2a+1 and 2a+2 internal edges. Both row-column shores have size n; the expanded left group has 3a+1 vertices, odd. A split of either high group crosses at least four old edges. The two-link cut is thus the only cut below four up to complement.
* For n=3a+1 even with n≥10, instead delete one internal edge on the right before subdivision, and make the two links land on its two endpoints. The internal counts are 2a and 2a+1; both shores have size n. The expanded left group has 3a vertices, odd. A cut splitting the left group costs at least four. With the left intact, a cut splitting the right either loses no internal crossing to the deleted edge or separates its endpoints; in the latter case it gains a crossing from at least one link. Again the only cut below four, up to complement, separates the two groups.

The resulting counts are 8a+8 and 8a+4 respectively, exactly the established optimum. These are simple probe graphs even when the internal skeleton has parallel edges: distinct midpoints register distinct cells. The two links alone are not an erasure failure: removing them detaches two odd components, and moving the first midpoint to make an even shore costs two additional reads. This explains why a conventional requirement of 4-edge connectivity on the suppressed core needlessly excludes entire families of optimum banks. This result protects the marked reads; the spectral data themselves are still assumed intact.

## Replay

The code checks the formula against exhaustive cuts in 512 loopless multigraph instances, and tests every three-entry deletion for the two-link constructions through order 32.

```js
function realization(n){
 const a=Math.floor(n/3), s=n%3,H=2*a+1,E=[], L=[];
 if((s!==1&&s!==2)||n<8)throw Error("order");
 for(let i=0;i<a;i++)for(let j=0;j<2;j++)L.push([i,(i+1)%a]);
 if(s===2)L.push([0,1]);
 const R=[];for(let i=0;i<a+1;i++)for(let j=0;j<2;j++)R.push([a+i,a+(i+1)%(a+1)]);
 if(s===1)R.pop();
 const M=[...L,...R], C=[[0,a+a],[1,a]];
 M.forEach(([u,v],i)=>E.push([u,H+i],[v,H+i]));
 return {H,M,C,E:[...E,...C],color:[...Array(a).fill(0),...Array(a+1).fill(1),...L.map(()=>1),...R.map(()=>0)]};
}
function cost(N,E){
 let best=Infinity;for(let m=1;m<(1<<(N-1));m++){
   let p=0;for(let i=m;i;i&=i-1)p^=1;
   if(!p)best=Math.min(best,E.reduce((t,[a,b])=>t+((m>>a^m>>b)&1),0));
 }return best;
}
function folded(H,M,C){
 let best=4;
 for(let m=1;m<(1<<(H-1));m++){
   let p=0, split=0,internal=0;
   for(let i=m;i;i&=i-1)p^=1;
   for(const [u,v] of M){split+=(m>>u^m>>v)&1;internal+=(m>>u&m>>v)&1;}
   const c=split+C.reduce((t,[u,v])=>t+((m>>u^m>>v)&1),0);
   best=Math.min(best,c+(split===0?2*((internal+p)&1):0));
 }return best;
}
for(let n=8;n<=32;n+=2)if(n%3){
 const {H,M,C,E,color}=realization(n);
 if(E.length!==2*n+2*Math.ceil((n+2)/3)||color.length!==2*n||color.reduce((a,b)=>a+b)!==n||
    E.some(([i,j])=>color[i]===color[j])||new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join())).size!==E.length)throw Error(n);
 if(folded(H,M,C)!==4)throw Error("fold "+n);
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
  const p=color.map((_,u)=>u), find=u=>p[u]===u?u:(p[u]=find(p[u]));
  for(let q=0;q<E.length;q++)if(q!==i&&q!==j&&q!==k){const [u,v]=E[q];p[find(u)]=find(v);}
  const S=new Map();for(let u=0;u<p.length;u++){const r=find(u);S.set(r,(S.get(r)??0)+1);}
  if(S.size>2 || (S.size===2&&[...S.values()].some(s=>!(s&1))))throw Error([n,i,j,k]);
 }
}
let rng=20261214;const rand=n=>((rng=(Math.imul(1664525,rng)+1013904223)>>>0)>>>8)%n;
for(let i=0;i<512;i++){
 const H=2+rand(5),M=[],C=[];
 for(const target of [M,C])for(let j=0,k=(target===M?2:0)+rand(5);j<k;j++){
  const u=rand(H),v=(u+1+rand(H-1))%H;target.push([u,v]);
 }
 if((H+M.length)%2)M.push([0,1]);
 const E=M.flatMap(([u,v],j)=>[[u,H+j],[v,H+j]]).concat(C);
 if(folded(H,M,C)!==cost(H+M.length,E))throw Error([H,M,C]);
}
```
