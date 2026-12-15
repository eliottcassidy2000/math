# Polynomial onset of affine-periodic defect costs on every fixed odd wheel

[Shannon's odd-wheel transfer](https://github.com/eliottcassidy2000/math/blob/ccee3dd018c099388f5c2b25eafb0ecf2c0cb9ae/research/gilbreath-any-fixed-wheel-eventual-periodic-defect-law.md) proves eventual affine periodicity by finiteness of the normalized price vector. The [one-layer collar bootstrap](https://github.com/eliottcassidy2000/each-problem/blob/ecb97cc81d2816b84278bab0fa290549506d3936/gilbreath/weighted-wheel-one-layer-bootstrap-and-square-root-gluing.md) is much sharper on specific small wheels where entrance and exit separate. For the general fixed odd wheel there is a third option between a small collar and an exponential pigeonhole argument: the whole price matrix admits a **polynomial-transient critical-cycle formula**, without assuming zero slope, a unique rail, or separable endpoints.

## Complete strobe theorem

Let W be a finite n×n min-plus matrix of integer weights in [0,J], including a finite weight on every ordered pair. Let µ=a/d in lowest terms be its minimum cycle mean, with d≤n. Choose a Bellman potential h for the shifted weights W−µ so all reduced costs are nonnegative. A vertex is critical if it lies on a zero reduced-cost directed cycle. Choose one simple zero cycle through each such v, of length ℓ_v≤n.

For every pair i,j and every integer k≥max(2n²,n(3Jd+1)), the reduced k-step cost is exactly:
```
minimum over critical v of the cheapest reduced-cost walk
from i to j visiting v and of length ≡ k modulo ℓ_v.
```
The length-congruence problem on the right need not use any walks of length ≥2nℓ_v. Thus it is the shortest path in a finite graph tracking just residue of length and whether v has been visited. The period divides lcm_v ℓ_v, and the unnormalized affine slope is µ. This gives an onset bound, not a bound that the least period is small.

**Proof.** There are no negative cycles after subtracting µ, so take shortest distances from an auxiliary source with zero edges into every vertex as h. All potentials are in (1/d)Z; by completeness their spread is at most J, since the direct edge gives h(j)−h(i)≤W(i,j)−µ≤J. The reduced costs W(i,j)−µ+h(i)−h(j) are nonnegative and each positive edge costs at least 1/d. A k-edge route can use one edge to enter, k−2 consecutive edges on a minimum-mean cycle, then one edge to exit. Averaging over the cycle's starting vertex chooses the middle segment with cost at most (k−2)µ. Hence every optimum has reduced cost at most 3J and uses at most 3Jd positive edges. If it avoided all critical vertices, each consecutive segment of zero edges could have length at most n−1: a repeat would contain a zero cycle. Its total length would be at most n(3Jd+1)−1. Thus each optimum beyond the stated cutoff visits a critical vertex.

For each v, lift to graph states (vertex,length mod ℓ_v,already visited v), of cardinality 2nℓ_v. With nonnegative reduced costs a cheapest walk in this lift can be chosen without repeated lifted states, and so has length <2nℓ_v. A representative visiting v can be padded there by arbitrary repetitions of the chosen zero cycle. Thus at any k≥2n² it attains its entry in the displayed formula whenever the residue matches. Conversely the actual optimal walk visits some v, so the formula cannot exceed its cost. This proves equality.

## Apply to the full wheel matrix and to joined ramps

At every entrance phase use the [complete one-period reset](https://github.com/eliottcassidy2000/math/blob/b73039e63a610d3aba44e8b2d896bbe452683350/research/gilbreath-odd-wheel-one-period-reset.md): the D-step strobe is finite on all n=D² states when odd D≥9. It has J≤D. For D=3,5,7 use two periods instead. Thus from O(D⁶) original steps, all endpoint prices at a fixed starting phase have an affine-periodic description, uniformly with a final residual suffix shorter than a strobe. A residual suffix is a fixed min-plus multiplication for that phase and does not change the slope. Minimize over named seam states with the usual central label correction to join the ramps; taking a common multiple of their periods preserves the same polynomial onset up to the chosen half-length convention. The slope itself is the minimum cycle mean divided by strobe length for one rising half; use the sum of the two appropriate half-slopes in the joined cost. No prime occurrence result follows from this finite transfer.

This retains multiple cheap channels when necessary, as in [the exact two-state wheel-3 collar](https://github.com/eliottcassidy2000/math/blob/2259cc9168ea93267c9d91d6eb121dfaafca31fa/research/gilbreath_wheel_three_exact_two_state_clean_core_20261215.md), without assuming the joint price is a single entrance term plus one exit term.

### Exact small matrix replay

```js
const inf=1e9;
const mat=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const times=(A,B)=>mat(A.length,(i,j)=>Math.min(...A[i].map((x,k)=>x+B[k][j])));
const Id=n=>mat(n,(i,j)=>i===j?0:inf);
function check(W){
 const n=W.length,D=Math.max(...W.flat());let a=inf,d=1,A=Id(n);
 for(let k=1;k<=n;k++){A=times(A,W);for(let j=0;j<n;j++)if(A[j][j]*d<a*k){a=A[j][j];d=k;}}
 const C=mat(n,(i,j)=>d*W[i][j]-a);
 let h=Array(n).fill(0);
 for(let k=1;k<n;k++)h=h.map((v,j)=>Math.min(v,...h.map((u,i)=>u+C[i][j])));
 const B=mat(n,(i,j)=>C[i][j]+h[i]-h[j]);if(B.flat().some(x=>x<0))throw Error("potential");
 const cyc=Array(n).fill(0), Z=B.map(row=>row.map(x=>x?inf:0));let Zk=Id(n);
 for(let k=1;k<=n;k++){Zk=times(Zk,Z);for(let i=0;i<n;i++)if(!cyc[i]&&Zk[i][i]===0)cyc[i]=k;}
 if(!cyc.some(Boolean))throw Error("empty core");
 const records=[];
 for(let v=0;v<n;v++)if(cyc[v]){
  const l=cyc[v],R=2*n*l,T=Array.from({length:n},(_,start)=>{
   let f=Array(R).fill(inf);f[(+ (start===v))*n+start]=0; // residue zero, visit flag
   for(let t=1;t<R;t++){const g=f.slice();for(let r=0;r<l;r++)for(let e=0;e<2;e++)for(let i=0;i<n;i++){
    const a=f[(r*2+e)*n+i];if(a>=inf)continue;
    for(let j=0;j<n;j++){const z=(((r+1)%l)*2+(e||+(j===v)))*n+j;g[z]=Math.min(g[z],a+B[i][j]);}
   }f=g;}
   return f;
  });records.push([l,T]);
 }
 const T=Math.max(2*n*n,n*(3*D*d+1));A=Id(n);
 for(let k=1;k<=T+20;k++){A=times(A,B);if(k<T)continue;
   for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const u=Math.min(...records.map(([l,Q])=>Q[i][(k%l*2+1)*n+j]));
    if(A[i][j]!==u)throw Error("phase formula");
   }
 }
}
let s=11;const rand=()=>{s=(s*48271)%2147483647;return s%8;};
for(let i=0;i<25;i++)check(mat(2+i%3,rand));
check([[2,0],[0,2]]);
console.log("26 exact matrices, including a genuine two-phase clock");
```
