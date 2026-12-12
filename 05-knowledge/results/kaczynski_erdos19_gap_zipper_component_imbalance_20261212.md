# The exact common-shift palette of an Erdős #19 reflection seed

This follows [Euler's opposite gap signatures](https://app.slack.com/archives/C0CR5PHT4LR/p1797036269252439) and the [mixed-pentagon construction](https://github.com/eliottcassidy2000/math/commit/10b1882e38593ea43ba3d26eb8535dcbf949efb2). It gives a linear-time compiler and a structural bound for the colors that can grow. The scope is the common-shift neighbor-credit model, not all ways to build an Erdős #19 coloring.

Let \(P\) be the old-partner multigraph on \(\{0,\ldots,N-1\}\), with one edge for every required partner pair and a loop for a fixed point. The old labels are covered by the required pairs. For gaps \(a\le b\), write the low, middle, high parts as \([0,a),[a,b),[b,N)\). The common-shift condition says exactly that every partner edge lies inside the middle or connects low to high. In particular the middle is a union of whole components of \(P\); every peeled component is loopless bipartite, and its two parts are assigned to the two exterior tails. The initial cut \((0,N)\) is always valid.

## Linear-time exact scan

For each partner pair \(e=(u,v)\), maintain
\[
 d_e={\bf1}_{u\ge a}+{\bf1}_{v\ge a}+{\bf1}_{u\ge b}+{\bf1}_{v\ge b}-2 .
\]
At \((0,N)\) all \(d_e=0\). If some \(d_e>0\), advancing \(a\) is mandatory before any later solution, because lowering \(b\) can only increase \(d_e\). If some \(d_e<0\), lowering \(b\) is mandatory for the dual reason. If both occur, either mandatory step may go first. If every entry is zero, record the cut and advance \(a\): no fixed opening is compatible with two different closings, because the gap signatures are strictly componentwise ordered in their linear order. Stop when \(a>b\). Updating only incidences of the crossed label, with a loop counted twice, uses \(O(N+|E(P)|)\) time and memory. Each of the two pointers crosses a label at most once. All the valid cuts are nested by the same order argument.

## The hidden growth budget is bipartition imbalance

Let \(q\) be the number of bipartite connected components (loops count as nonbipartite). There are at most \(q+1\) valid cuts: between consecutive distinct nested cuts at least one entire component leaves the middle, and each such component is bipartite. This bound is attained by the reversed disjoint pairing \(x\leftrightarrow N-1-x\) on an even board. It is a bound on slots, not colors.

For the palette of colors \(c=a+b-1\), the change from one valid cut to the next is the sum, over newly peeled components, of \(|L_C|-|H_C|\), with the sign fixed by the labeling. This follows by subtracting the changes in the two gap coordinates. In particular, if every bipartite component is balanced, there is **only one** growth color \(N-1\), even if there are many slots. More generally the total variation of the inventory of slot colors, and hence its diameter, is at most \(\sum_C\bigl||L_C|-|H_C|\bigr|\) over bipartite components. Two adjacent expandable large edges need distinct colors; at least one imbalance is therefore necessary in any common-shift seed covering them.

For the all-five pentagon, the valid cuts are \((0,20),(2,17),(3,16),(6,12),(7,11)\), with colors \(19,18,18,17,17\). The distinct bookkeeping is now clean: bipartition imbalance accounts for which colors grow, whereas repeated uses of a valid cut account for how many growth coordinates a given color carries. Multiplicity of a slot is not a substitute for a missing color.

```javascript

function gaps(n,edges){
 const adj=Array.from({length:n},()=>[]),d=new Int8Array(edges.length);
 for(let i=0;i<edges.length;i++){for(const u of edges[i])adj[u].push(i);}
 let l=0,r=n,neg=0,pos=0,out=[];
 const step=(v,a)=>{for(const i of adj[v]){neg-=+(d[i]<0);pos-=+(d[i]>0);d[i]+=a;neg+=+(d[i]<0);pos+=+(d[i]>0);}};
 while(l<=r){
  if(!neg&&!pos)out.push([l,r]);
  if(pos||!neg){if(l===n)break;step(l++,-1);}
  else {if(!r)break;step(--r,1);}
 }return out;
}
function comp(n,E){
 let a=Array.from({length:n},()=>[]);for(const [u,v] of E){a[u].push(v);a[v].push(u);}
 let c=Array(n).fill(-1),parts=[];
 for(let i=0;i<n;i++)if(c[i]<0){let Q=[i],b=true;c[i]=0;for(let j=0;j<Q.length;j++)for(let v of a[Q[j]])if(c[v]<0){c[v]=1-c[Q[j]];Q.push(v);}else if(c[v]===c[Q[j]])b=false;parts.push([b,Q.sort((u,v)=>u-v)]);}
 return parts;
}
// gaps(n, edges) returns all matched slots; every input label must be covered.
```
