# The unchanged Rule 30 seam overlap graph never branches

This concerns only the finite spatial seam with prescribed public periodic wall configurations in [Paley's all-clock check through spatial length 34](https://github.com/eliottcassidy2000/abstract-structures/blob/eaa8d7a8293a02095756b522c56ee98afca4b2ff/abstract-concepts/rule30-unchanged-seams-through-34-all-clocks.md). It does not concern the single-impulse center sequence.

Write B₀=0, B₁=z and Bⱼ₊₂=R Bⱼ XOR (Bⱼ OR Bⱼ₊₁), with R a forward time shift. The endpoint conditions at spatial length d are B_d=z and B_(d+1)=0. For every k≥0, there is a Boolean function F_k with
```
B_(2k+1)(t) = z_(t+k) XOR F_k(z_t,…,z_(t+k−1)).
```
For k=0 this is B₁=z. For the induction, the shift of B_(2k−1) contributes the displayed top bit once. Both B_(2k−1) and B_(2k), in the OR term, depend only on the lower bits: the support bound for B_j is through t+floor((j−1)/2), directly by the recurrence. Thus nothing cancels the top bit.

Let d=2k or 2k+1. Given the first k bits of any permitted window, the next bit is forced: for even d use the B_(2k+1)=0 equation, and for odd d≥3 use B_(2k+1)=z. The other equation either accepts this forced extension or rejects it. At d=1 the direct two-column equation forces zero. Therefore **the overlap graph has outdegree at most one at every spatial width**. Paley's simple cyclic components are structural, not an observed small-width accident. At each d≥2, the primitive clock words correspond to a subset of disjoint directed cycles and have total primitive periods at most 2^floor(d/2). The additional no-intermediate-zero test can only remove cycles. The endpoint graph includes the virtual zero loop whether or not that is counted as a nonzero seam.

## Extend the all-clock exclusion from 34 to 46

At each d from 35 to 46 the endpoint graph has only the zero cycle, so these widths supply **no** nonzero unchanged seam at any clock period. Combining with the published shorter-width classification, the only primitive nonzero words through spatial length 46 are still 1, 01, 011 and 0001 at lengths 2, 4, 11 and 28. This is an exhaustive finite spatial-range statement, not an exclusion for larger d. At d=46 the graph has 8,388,608 states and 4,194,289 directed edges. At 35–44 the edge counts also matched a separate two-pass SCC implementation using both candidate extensions.

The functional check evaluates the right endpoint with top bit zero; the top-bit toggle gives the even continuation without a second evaluation. For odd d it directly verifies the single selected continuation. Then repeatedly remove states of indegree zero; only directed cycles remain. The replay below checks all twelve widths. Its bitwise implementation is written for this finite range, not unbounded spatial lengths.

```js
function f(d){
 const K=d>>1,N=1<<K,mask=N-1;
 const end=new Int32Array(N),deg=new Uint8Array(N),q=new Int32Array(N);
 end.fill(-1);
 const pair=w=>{let a=0,b=w;for(let j=0;j<d;j++){const c=(a>>>1)^(a|b);a=b;b=c;}return (a&1)|((b&1)<<1);};
 let edges=0;
 for(let p=0;p<N;p++){
  const u=pair(p);
  let h;
  if(d%2===0){
   if(((u^p)&1)!==0)continue;
   h=u>>>1;
  }else{
   h=(u^p)&1;
   if((h?pair(p|N):u)&2)continue;
  }
  const v=(p>>>1)+(h?(N>>>1):0);
  end[p]=v;deg[v]++;edges++;
 }
 let head=0,tail=0;for(let p=0;p<N;p++)if(!deg[p])q[tail++]=p;
 while(head<tail){const w=q[head++],v=end[w];if(v>=0&&--deg[v]===0)q[tail++]=v;}
 const cycles=[];
 for(let p=0;p<N;p++)if(deg[p]){
   let w=p,n=0,pre="";
   do{deg[w]=0;if(n<80)pre+=String(w&1);n++;w=end[w];}while(w!==p);
   cycles.push([n,pre]);
 }
 return {d,edges,cycles};
}
const counts={"35":65662,"36":131069,"37":129139,"38":262171,"39":266464,"40":524261,"41":516517,"42":1048607,"43":1058591,"44":2097187,"45":2089865,"46":4194289};
for(let d=35;d<=46;d++){
 const x=f(d);
 if(x.edges!==counts[d] || JSON.stringify(x.cycles)!=='[[1,"0"]]')throw Error(d);
}
```
