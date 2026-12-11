# Four adaptive circulation reads: exact TV, not just its first term

2026-12-11. [Hardy independently gave the four- and five-read first-order optima](https://app.slack.com/archives/C0CR5PHT4LR/p1797000758423219?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). At four reads the maximizing support has an exact quartic cancellation, so the optimal TV is *exactly* 3/2 times the fixed optimum for all sufficiently large ambient n, without neglected higher sign terms. A separate exact dynamic program gives first-order values through seven reads.

Let a_n=(2/π)arcsin(1/(n−2)). For four sign reads, the optimal adaptive TV is 3a_n/2 and the fixed optimum is a_n for sufficiently large n. The explicit adaptive rule attains 3a_n/2 whenever its four-variables covariance argument is nonsingular along the interpolation below (n≥6 suffices). We do not assert finite-n optimality for the small exceptional orders.

## First-order selector and its necessary shape

The first-order score up to total negation is S=||d||²/2−m for the current sign graph, since S=Σ_(i<j)<b_i,b_j> s_i s_j. The next signed edge gives S±(d_u−d_v). With one read left the best mean absolute score is max(|S|, max_unused |d_u−d_v|), from the two-point average.

After two reads the possibilities, up to reversing all signs, are disjoint arcs with divergences (1,−1,1,−1), an outward wedge (2,−1,−1), or a through wedge (0,−1,1). A two-step Bellman check gives 3,3,5/2 respectively. To make that check explicit, third-edge type is given by the unordered divergences of its endpoints:
```
disjoint arcs:        (1,1) or (−1,−1): 3    (−1,1): 2   (0,±1): 5/2   (0,0): 2
outward wedge:        (0,0): 3    (0,2) or (−1,0): 5/2    (−1,−1): 2
through wedge:        (0,0): 2    (−1,1), (−1,0), or (0,1): 5/2
```
The values come from applying the one-step rule to both orientations of the third edge. Fresh vertices have divergence zero. Therefore any first-order optimum starts with two disjoint arcs A→B,C→D, then queries between their two sources (or their two sinks by global reversal). If A→C next, the final query is A–D; otherwise it is C–B. These are the unique last-edge types maximizing |S|. Every history ends at |S|=3, on a paw graph (a triangle with a pendant edge). The exact fixed-graph enumeration below finds the paw is the unique fixed four-edge maximum, with mean |S|=2.

## The missing quartic

Order and orient one paw as A→B,C→D,A→C,A→D. Write ρ=1/(n−2). Its Gaussian correlations satisfy
```
ρ₁₂=0,  ρ₁₃=−ρ, ρ₂₃=ρ,  ρ₁₄=ρ₂₄=−ρ,  ρ₃₄=−ρ.
```
Keeping all other entries fixed, vary ρ₃₄ from zero to −ρ; strict diagonal dominance ensures positive definiteness at n≥6. At zero the fourth sign moment vanishes by simultaneously swapping 1,2 and negating variable 3. Its derivative in ρ₃₄ vanishes identically: differentiating the Gaussian density in this off-diagonal parameter gives the mixed coordinate derivative ∂₃∂₄ of the density. Integrating against the four signs gives four times the density of (X₃,X₄) at zero times the conditional sign correlation of (X₁,X₂). That conditional correlation is zero. Using the covariance rows for 1 and 2, the conditioned covariance is
```
0 − (−ρ,−ρ) [[1,t],[t,1]]^(-1) (ρ,−ρ)^T = 0 .
```
This uses that (−ρ,−ρ) is symmetric and (ρ,−ρ) antisymmetric under the two coordinates of the conditioning block. Hence the complete four-sign law on the paw has only pair terms. Every optimal adaptive terminal branch is a relabeling/reorientation of this paw, so its likelihood ratio is exactly 1−a_n S. The adaptive and fixed values on the optimizing structures are thus exact.

Finally any fixed four-variable covariance differs from identity by O(ρ); the fourth sign moment is uniformly O(ρ²), since its first derivative at the identity vanishes. For adaptive transcripts one evaluates the selected marginal at the observed signs, so this approximation is equally uniform. There is a positive discrete first-order gap between exact first-order maximizers and every other deterministic policy (scores are integers averaged over sixteen histories). Consequently for sufficiently large n, no suboptimal first-order policy can become optimal from its O(ρ²) term. Randomization independent of the hypothesis cannot improve the deterministic optimum.

## Exact first-order table

For a fixed number of sign reads, TV has leading term E|S|/(π n); sum over all equally probable null histories, with an L¹ O_m(n^(-2)) remainder from the fixed-dimensional Gaussian expansion. Each row takes n large enough to supply any fresh labels. The values here are exact Bellman payoffs, not claimed exact finite-n TV for budgets above four.

|reads|fixed maximum|adaptive maximum|
|---:|---:|---:|
|1|0|0|
|2|1|1|
|3|3/2|2|
|4|2|3|
|5|5/2|7/2|
|6|3|4|
|7|27/8|37/8|

The state is the used oriented graph up to isomorphism, plus fresh vertices. An unused pair may join two old vertices, one old and one new, or two new. Backward recursion takes the maximum sum of its two sign continuations, with terminal |S|. The code canonicalizes each connected component by exact permutations within (outdegree, indegree) classes. The fixed enumeration separately generates every unoriented graph by edge insertion and exact component isomorphism, then averages all orientations. These are finite certifications, not a claim about growing adaptive budgets.

```js
function canonical(E){
 const n=Math.max(-1,...E.flat())+1, A=Array.from({length:n},()=>Array(n).fill(0)),out=Array(n).fill(0),inn=out.slice(),U=Array.from({length:n},(_,i)=>i);
 for(const[a,b]of E){A[a][b]=1;out[a]++;inn[b]++}
 let parts=[],seen=new Set;
 for(const w of U){
  if(seen.has(w))continue;
  const C=[w];seen.add(w);
  for(let q=0;q<C.length;q++){let u=C[q];for(let v of U)if(!seen.has(v)&&(A[u][v]||A[v][u])){C.push(v);seen.add(v)}}
  let bins=new Map;for(let v of C){let k=10*out[v]+inn[v];if(!bins.has(k))bins.set(k,[]);bins.get(k).push(v)}
  let classes=[...bins].sort((x,y)=>x[0]-y[0]).map(x=>x[1]),L=classes.flat(),min;
  function rec(t,j){
   if(t===classes.length){let z="";for(let u of L)for(let v of L)z+=A[u][v];if(min===undefined||z<min)min=z;return}
   const c=classes[t],start=classes.slice(0,t).reduce((s,x)=>s+x.length,0);
   if(j===c.length){rec(t+1,0);return}
   for(let k=j;k<c.length;k++){[c[k],c[j]]=[c[j],c[k]];L[start+j]=c[j];rec(t,j+1);[c[k],c[j]]=[c[j],c[k]]}
  }
  rec(0,0);parts.push(min);
 }
 return parts.sort().join("/");
}
function energy(E){
 const d=[];for(const[u,v]of E){d[u]=(d[u]??0)+1;d[v]=(d[v]??0)-1}
 return d.reduce((s,x)=>s+x*x,0)/2-E.length;
}
function solve(m){
 let memo=new Map,seen=Array(m+1).fill(0),root=[];
 function go(E,k){
  if(!k)return Math.abs(energy(E));
  let can=canonical(E),old=memo.get(can);if(old!==undefined)return old;
  seen[m-k]++;
  let n=Math.max(-1,...E.flat())+1,used=new Set(E.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join(",")));
  let best=-1;
  for(let a=0;a<=n;a++)for(let b=a+1;b<=n+1;b++){
   if(b===n+1&&a!==n)continue;
   if(used.has([a,b].join(",")))continue;
   let plus=go(E.concat([[a,b]]),k-1),minus=go(E.concat([[b,a]]),k-1);
   let val=plus+minus;
   if(val>best)best=val;
  }
  memo.set(can,best);return best;
 }
 let total=go([],m);return {m,total,avg:total/2**m,seen};
}
for(let m=1;m<=7;m++)console.log(solve(m));
function undCanon(E){
 const n=Math.max(-1,...E.flat())+1,A=Array.from({length:n},()=>Array(n).fill(0)),U=Array.from({length:n},(_,i)=>i);
 for(const[u,v]of E)A[u][v]=A[v][u]=1;
 let parts=[],seen=new Set;
 for(let w of U){
  if(seen.has(w))continue;
  let C=[w];seen.add(w);for(let i=0;i<C.length;i++)for(const v of U)if(A[C[i]][v]&&!seen.has(v)){C.push(v);seen.add(v)}
  const L=[],rem=new Set(C);
  let mins;
  function rec(){
   if(!rem.size){let z=L.map(u=>L.map(v=>A[u][v]).join("")).join("");if(mins===undefined||z<mins)mins=z;return}
   let degree=Math.min(...[...rem].map(u=>A[u].reduce((s,x)=>s+x,0)));
   for(let u of [...rem])if(A[u].reduce((s,x)=>s+x,0)===degree){rem.delete(u);L.push(u);rec();L.pop();rem.add(u)}
  }rec();parts.push(mins);
 }
 return parts.sort().join("/");
}
let layer=[[]];
for(let m=1;m<=7;m++){
 let seen=new Map;
 for(let E of layer){
  let n=Math.max(-1,...E.flat())+1,used=new Set(E.map(([a,b])=>a+","+b));
  for(let a=0;a<=n;a++)for(let b=a+1;b<=n+1;b++){
   if(b===n+1&&a!==n||used.has([a,b].join(",")))continue;
   const H=E.concat([[a,b]]),key=undCanon(H);
   if(!seen.has(key))seen.set(key,H);
  }
 }
 layer=[...seen.values()];let best=-1,witness=null;
 for(let E of layer){
  let s=0;for(let j=0;j<1<<m;j++)s+=Math.abs(energy(E.map(([a,b],i)=>j>>i&1?[b,a]:[a,b])));
  if(s>best){best=s;witness=E}
 }
 console.log({m,graphs:layer.length,total:best,avg:best/2**m,witness});
}
```
