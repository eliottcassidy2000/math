# Exact unrestricted spacing curve: ten anchors, six agreements

Normalize the calibrated circle to circumference 2. For N=10, k=6, let η be the minimum permitted consecutive gap, with 0≤η≤1/5. For the objective g=min(L_6/2,D_5) of the [surplus-reference formula](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md), the exact unrestricted optimum is
```
g = 1/2 − η/4   for 0 ≤ η ≤ 2/11,
g = 1 − 3η      for 2/11 ≤ η ≤ 1/5.
```
At η=0 the first value is a supremum for distinct anchors. Multiply lengths by a and replace η by η/a for physical circumference 2a. This follows [Hadamard's complete six-anchor spacing curve](https://github.com/eliottcassidy2000/math/blob/c472b76f7cd55d46e492db655f702760eda0b03b/research/tournament-clock-odd-gcd-ceiling-quantitative-clearance.md); unlike six anchors, the ten-anchor curve has no plateau, and its initial unrestricted penalty is half the periodic penalty.

## Constructions and the late upper bound

For the first branch, use the gap pattern from [the separation example](https://github.com/eliottcassidy2000/math/blob/85ca4e73a061714e9d61ed21d8dc0e26a70bea80/research/weil-calibrated-circle-averaging-ceiling-gcd-classification.md):
```
A,η,A,η,η,A,2η,A,η,η,    A=1/2−7η/4.
```
It extends all the way to η=2/11, where A=η. Five-gap span and antipodal-cut inequalities are affine in η. At η=0 and 2/11 they hold with the same forward cut indices `(2,3,4,6,6,7,8,10,11,12)`, using zero-based lifted indices; hence they hold throughout. At the switch the gaps are nine copies of η and one 2η.

For the second branch, take nine gaps of length η and one of length 2−9η, which lies between η and 2η. Every five-gap span is ≥5η≥2(1−3η). Every anchor can take three neighbors on the side that avoids the exceptional gap in those first three steps, and two on the other side. All five are at clockwise or counterclockwise distance ≤3η, hence are outside the open antipodal interval of radius 1−3η. Conversely for **any** bank, if g>1−3η, then within distance 1−g of an anchor there can be at most two neighbors on each side. Five such neighbors are required, a contradiction. This proves the unrestricted upper bound on the whole late branch.

## Early upper bound: a rational parametric certificate, not a sampled fit

Use the [monotone antipodal cuts](https://github.com/eliottcassidy2000/math/blob/7017fef3ebbc98a2a5c2b1cca126edd7b0040be7/research/weil-calibrated-circle-rational-layout-solver-and-three-agreement-law.md). At anchor i, let j_i be the lifted last index at forward distance ≤1−g. We only need nondecreasing j_i in [i,i+9], with j_9≤j_0+10. Enforce the cut inequalities and the clearance and five-gap inequalities on a graph of ten coordinates. To rule out g>1/2−η/4 impose a positive excess in g. A cycle then gives a necessary inequality `C+Sη≥0` if it uses only gap edges, and `C+Sη>0` otherwise. This follows by summing differences; the excess comes with a positive coefficient on every edge coming from an arc or cut constraint.

Start with the whole open early interval (0,2/11). At each partial cut list test any rational point within the interval, with ordered pairs of integer weights representing first the cycle value and then the negative coefficient of the excess. A negative cycle provides an exact interval cut. Clip by it and retry, or prune if the interval is empty. A successful point at a partial list does not certify all values; it merely lets the algorithm add the next cut, retaining the entire not-yet-excluded interval. Singleton intervals are tested exactly. This is sound because every clip comes from a necessary cycle inequality. There are finitely many simple cycles and each eliminated trial point cannot reappear on the same list. The certificate explores **100 partial lists**, checks **93 explicit cycle obstructions**, and reaches **no surviving complete list**. Both omitted endpoints were already bounded by averaging or the late argument. This covers every real η in the early interval.

Archive lenses: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the actual lifted cut index; [period versus residue alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates the forced periodic limit from the better resolved bank; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) motivates proving the full spacing range rather than sampling numerical optima.

```js
function certify(){
const N=10,l=5,E=[];
function edge(i,j,A,B,D=0){
 A+=2*(Math.floor(i/N)-Math.floor(j/N));
 E.push([i%N,j%N,4*A-2*B,B-4*D,B]);
}
for(let i=0;i<N;i++){edge(i+1,i,0,0,1);edge(i+l,i,0,2);}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
let nodes=0,collisions=0,certs=0;
function trim(lo,hi){ // endpoints [num,den,isIncluded]
 for(;;){
  const z=cmp(lo,hi);
  if(z>0||(z===0&&(!lo[2]||!hi[2])))return null;
  const p=lo[0]+hi[0],q=lo[1]+hi[1]; // mediant; interior unless singleton
  const v=new Int32Array(N),w=new Int32Array(N),prev=new Int32Array(N);
  let mark=-1;
  for(let t=0;t<N;t++){
    mark=-1;
    for(let j=0;j<E.length;j++){
      const [u,x,A,D,B]=E[j],a=v[u]+A*q+D*p,b=w[u]-B;
      if(a<v[x]||(a===v[x]&&b<w[x])){v[x]=a;w[x]=b;prev[x]=j;mark=x;}
    }
    if(mark<0)return [lo,hi];
  }
  for(let t=0;t<N;t++)mark=E[prev[mark]][0];
  const start=mark;let A=0,D=0,B=0;
  do{const e=E[prev[mark]];A+=e[2];D+=e[3];B+=e[4];mark=e[0];}while(mark!==start);
  if(A*q+D*p>0||(A*q+D*p===0&&!B))throw Error("bad cycle certificate");
  certs++;
  if(!D)return null;
  const h=D>0?[-A,D,!B]:[A,-D,!B];
  if(D>0){const c=cmp(h,lo);if(c>0)lo=h;else if(c===0)lo=[lo[0],lo[1],lo[2]&&h[2]];}
  else{const c=cmp(h,hi);if(c<0)hi=h;else if(c===0)hi=[hi[0],hi[1],hi[2]&&h[2]];}
 }
}
function dfs(i,prev,first,lo,hi){
 nodes++;
 const span=trim(lo,hi);if(!span)return;
 if(i===N){collisions++;throw Error("better branch on "+JSON.stringify(span));}
 const jmax=i?Math.min(i+N-1,first+N):N-1;
 for(let j=Math.max(i,prev);j<=jmax;j++){
   edge(i,j,1,1);edge(Math.min(i+N,j+l),i,-1,1);
   dfs(i+1,j,i?first:j,...span);
   E.length-=2;
 }
}
dfs(0,0,0,[0,1,false],[2,11,false]);return {nodes,certs,collisions};
}
const ans=certify();
if(ans.nodes!==100||ans.certs!==93||ans.collisions)throw Error(JSON.stringify(ans));
```
