# Erdős #7: late cofactors forced by the last six-extra chart

**PROVED.** In the [unique shallow six-extra chart](erdos7_unique_six_extra_leaf_pattern_erdos_20261210.md), consider the following nineteen late original 3-free cofactors:
$$
\{11,55,77,385,275,121;\ 13,65,91,143;\ 17,85,119;\ 19,95,133;\ 23,115,161\}.
$$
At least **12** must have active labels on the leaf. If cofactor 11 is absent, at least **17** must occur. Moreover at least three of $\{11,55,77,385\}$ must occur. These conditions concern original cofactors, not projections after discarding early prime coordinates.

Two useful cross-conditions hold:
* If the 175 primary has no intersection with the surviving early grid **after pure deeper power rules**, at least **18 of the nineteen** occur. A larger explicitly listed test forces 22 named late cofactors here.
* If the 245 primary is inactive in that same sense, or if the mod-49 primary hits a one-cell column, at least **16 of the nineteen** occur.

These are necessary conditions for the surviving six-extra branch, not a cover construction or a resolution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Remove missing cofactor contributions before the hinge

On the original early reference grid of mass $J=8/35$, the smooth survivor is at least $13/32$ in conditional units. This is the $4+1$ calculation from [the exact chart slack identity](erdos7_six_extra_remaining_grid_slack_125_625_343_20261210.md): three adjacent cells are removed in the short row, and the worst pure deeper charges are in the full row and the double column, with their intersection counted once. For reference, these charges are $4/(20\cdot7)+2/(42\cdot5)-1/(20\cdot42)$, and the other smooth mixed classes have total reciprocal sum at most $1/24-1/35$. If mod 175 or 245 is inactive, add $1/(175J)=1/40$ or $1/(245J)=1/56$ to the floor. If mod 49 is in a one-cell column, the same slack identity gives a gain at least $1/(245J)=1/56$ from the pure-7 charge, without assuming anything about 245.

Use the [tuned distortion certificate](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md) unchanged: it gives a total late-primary upper bound $B=0.433973321373766230249875$. Write $R$ for the independent comparison integer of preceding primes and $V=\tau(R)$ at stage $p$. The general scalar comparison bounds the primary mass in that stage by the positive-part hinge, divided by $1-\delta_p$, on a sum with one term per actually available cofactor. In the baseline proof this sum was overestimated by allowing **every** possible earlier divisor and positive exponent. If a known cofactor $dp^e$ is absent, one term of that comparison sum can be removed from the universal sum. It is exactly $p^{-e}{\bf1}_{d\mid R}$. This follows from [Dai–Li–Li–Yi, Theorem 2.6 and equation (12)](https://arxiv.org/html/2611.15110v1#S2.SS2); it does not imply a pointwise divisibility comparison in the actual labeled fibers.

Hence for a missing list $\mathcal A$ at stage $p$, the reduction from the underlying unrestricted expectation is
$$
\frac1{1-\delta_p}
\mathbb E\min\left\{
\left(\frac{V}{p-1}-\delta_p\right)_+,\,
\sum_{dp^e\in\mathcal A}p^{-e}{\bf1}_{d\mid R}
\right\}.
$$
Compute a lower bound by retaining the exact tuples of preceding exponents at most 5, rounding each nonnegative term down. This is safe to subtract from the globally upper-rounded $B$. All new charges are reductions from the same certificate, and may be summed over different primes. Within a stage the minimum is taken **after** summing the missing terms; adding singleton corrections would overcount clipped histograms. The replay uses the same caps, including $1000/571$ on 7, and the same thresholds that supplied $B$.

## Exact consequences

For each of the five stage banks displayed above, enumerate all subsets and record the **least** certified reduction at each missing cardinality. Combine these five exact tables by min-plus convolution. At seven missing the maximal residual upper bound from this test is $0.4064151066488783\ldots$; at eight missing it is below $.400$. Thus no eight or more can be missing. If 11 is required missing, the constrained convolution instead allows at most two misses, including 11. Under the extra early floors for inactive 175 and inactive 245 or one-cell 49, at most one and at most three misses respectively are allowed. The direct pair checks for the four-cofactor bank and the enlarged named lists below are also exact.

With 175 inactive, the following 22 must all be present:
$$
11,13,17,19,23,55,65,77,85,91,95,115,119,133,143,161,187,221,275,385,539,1925 .
$$
With 11 absent the following seventeen are individually forced:
$$
13,17,19,23,55,65,77,85,91,95,115,119,133,143,161,275,385 .
$$
These lists are explicit certified inclusions, not a claim that other cofactors can be omitted.

```js
const tab={11:200,13:325,17:245,19:245,23:275,29:275,31:275,37:255,43:300,53:310,73:330,97:330,149:325,257:300};
const dh=p=>tab[p]??(p<1000?300:245);
const primes=[5,7,11,13,17,19,23];
function comp(missing){
 const G=new Map();
 for(const x of missing){
  let p=primes.filter(q=>x%q===0).at(-1), ee=1, aux=x/p;
  if(!p||p<11)throw Error('test outside stage bank');
  while(aux%p===0){aux/=p;ee++;}
  if(!G.has(p))G.set(p,[]);
  G.get(p).push([BigInt(aux),BigInt(p)**BigInt(ee)]);
 }
 const W=10n**24n;
 let sum=0n;
 for(const [p,ms] of G){
  const pn=BigInt(p),h=BigInt(dh(p)),cc=1000n-h,s=pn-1n;
  const E=primes.filter(r=>r<p);const rat=(r,e)=>{const rn=BigInt(r),c=BigInt(r===5?400:r===7?571:1000-dh(r));return e===0?[(c*rn-1000n),c*rn]:[1000n*(rn-1n),c*rn**BigInt(e+1)];};
  const M=ms.map(x=>x[1]).reduce((a,b)=>a>b?a:b,1n);
  function go(i,dep,R,n,d){
   if(i===E.length){
    const u=1000n*dep-h*s;if(u<=0n)return;
    let removed=0n;
    for(const [m,den] of ms)if(R%m===0n)removed+=M/den;
    const u0=u*M, cut=1000n*s*removed;
    sum+=(n*W*(u0<cut?u0:cut))/(d*cc*s*M);
    return;
   }
   const r=E[i];let pow=1n;
   for(let j=0;j<=5;j++){const [a,b]=rat(r,j);go(i+1,dep*BigInt(1+j),R*pow,n*a,d*b);pow*=BigInt(r);}
  }
  go(0,1n,1n,1n,1n);
 }
 return sum;
}
const base=433973321373766230249875n;
const W=10n**24n;
const banks=[[11,55,77,385,275,121],[13,65,91,143],[17,85,119],[19,95,133],[23,115,161]];
function profile(without11){
 let V=new Map([[0,0n]]);
 for(const L of banks){
  const B=new Map();
  for(let i=0;i<1<<L.length;i++){
   const M=L.filter((_,j)=>i>>j&1);
   if(without11&&L.includes(11)&&!M.includes(11))continue;
   const k=M.length, r=comp(M);
   if(!B.has(k)||r<B.get(k))B.set(k,r);
  }
  const next=new Map();
  for(const [k,u] of V)for(const [l,v] of B)
   if(!next.has(k+l)||u+v<next.get(k+l))next.set(k+l,u+v);
  V=next;
 }
 return V;
}
const fails=(absence,a,b)=>32n*BigInt(b)*(base-absence)<(13n*BigInt(b)+32n*BigInt(a))*W;
for(const [missing,a,b,want] of [[false,0,1,7],[false,1,40,1],[false,1,56,3],[true,0,1,2]]){
 const rows=[...profile(missing)].filter(([,v])=>!fails(v,a,b));
 const largest=Math.max(...rows.map(([i])=>i));
 if(largest!==want)throw Error("presence count");
}
const S=[11,55,77,385];
for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
 if(!fails(comp([S[i],S[j]]),0,1))throw Error("missing pair");
}
const all175=[11,13,17,19,23,55,65,77,85,91,95,115,119,133,143,161,187,221,275,385,539,1925];
const all11=[13,17,19,23,55,65,77,85,91,95,115,119,133,143,161,275,385];
for(const q of all175)if(!fails(comp([q]),1,40))throw Error("175 test");
for(const q of all11)if(!fails(comp([11,q]),0,1))throw Error("11 test");
console.log("four min-plus frontiers, six pair checks and 39 individual checks passed");

```
