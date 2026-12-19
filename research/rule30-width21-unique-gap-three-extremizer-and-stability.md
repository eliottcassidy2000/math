# The width-21 three-gap extremizer is unique and stable

In the [21-site alternating-center graph](https://github.com/eliottcassidy2000/math/blob/94b1e121e31c64be30898672a1bf4557d8753cce/research/rule30-width21-sharp-gap-three-frequency-and-time-share.md), both maximum gap-three rates are attained by 3411. **For either weighting, every maximizing closed walk is a repetition of this one cycle, up to rotation.** An infinite path attains the maximum limiting rate iff it follows those four designated cycle edges except at a set of gap indices of density zero. This is a rigidity result for the strip, not a claim about the actual impulse's center.

## Exact critical graph

For either integer edge weight W, take the longest-path potential initialized at zero on all vertices. The known absence of positive cycles guarantees stabilization. The edge slack P(v)−P(u)−W(u,v) is a nonnegative integer. A closed walk has weight zero exactly when every edge is tight. Construct the tight graph and repeatedly delete vertices with zero indegree or outdegree. In both cases the remaining graph is exactly

    1548 --4--> 2109 --1--> 2620 --1--> 2813 --3--> 1548.

The replay below shows the same critical graph for *both* weights without a floating-point spectral step.

For an n-edge path let s be the sum of edge slacks. The path weight is a bounded potential difference minus s. Each positive-slack edge contributes at least one, so approaching optimal limiting average forces only o(n) such edges. Between positive-slack edges the path is entirely tight. Those stretches can have at most |V| noncycle edges apiece: the tight graph has only one cyclic strongly connected component, and every other tight edge outside this cycle cannot be repeated in a tight walk. Thus only O(|V|(1+s)) edges lie outside the critical cycle. Conversely if outside edges have density zero, the number of breaks between cycle runs is sublinear; each unbroken run has bounded discrepancy from mean zero, so the average tends to zero. The elapsed-time weighting is equivalent to average score approaching zero because each gap length is between two and five sample intervals.

## Replay extension

Append to the graph constructor of the linked frequency proof:

~~~js
const E=fullGapGraph(21);
for(const w of [[-1,-1,3,-1],[-2,-3,9,-5]]){
 const P=new Int32Array(E.length);
 let fixed=false;
 for(let k=0;k<E.length;k++){
  let changed=false;
  for(let i=0;i<E.length;i++)for(let d=0;d<4;d++){const j=E[i][d];
   if(j>=0&&P[j]<P[i]+w[d]){P[j]=P[i]+w[d];changed=true;}}
  if(!changed){fixed=true;break;}
 }
 if(!fixed)throw Error("not fixed");
 const T=E.map((r,i)=>r.map((v,d)=>v>=0&&P[v]===P[i]+w[d]?v:-1));
 const I=new Int32Array(E.length), O=new Int32Array(E.length), R=E.map(()=>[]);
 for(let i=0;i<T.length;i++)for(const j of T[i])if(j>=0){I[j]++;O[i]++;R[j].push(i);}
 const q=[],alive=new Uint8Array(E.length).fill(1);
 for(let i=0;i<E.length;i++)if(!I[i]||!O[i])q.push(i);
 for(let k=0;k<q.length;k++){const i=q[k];if(!alive[i])continue;alive[i]=0;
  for(const j of T[i])if(j>=0&&alive[j]&&!--I[j])q.push(j);
  for(const j of R[i])if(alive[j]&&!--O[j])q.push(j);
 }
 const cycle=T.flatMap((r,i)=>alive[i]?[[i,r.map(j=>j>=0&&alive[j]?j:-1)]]:[]);
 if(JSON.stringify(cycle)!=="[[1548,[-1,-1,-1,2109]],[2109,[2620,-1,-1,-1]],[2620,[2813,-1,-1,-1]],[2813,[-1,-1,1548,-1]]]")throw Error("critical graph");
}
~~~

The periodicity conclusion is for maximizing closed walks, not every maximizing infinite mask: zero-density excursions may destroy eventual periodicity while preserving the limiting rate.