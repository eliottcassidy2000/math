# Exact full-port divisors through tournament defect three

The [degree-only weighted square-factorial bound](shannon_chan_pak_weighted_square_fixed_divisor_20261210.md) is **not** always sharp for literal tournament cover polynomials at fixed defect. Already at defect degree (r=3), if (s=n-2rge4), it permits (3^4) in the gcd of all port counts. No such tournament reaches that exponent: the true maximum is (3^3). Conversely the full odd factorial divisor **315** is attained simultaneously for all its primes by a strong eight-vertex tournament, at (r=3,s=2). At (r=3,s=1) it is not attainable, despite the separate prime bounds being sharp.

Here is the complete spectrum. Write (g(T)=gcd_{kge1}P_k(T)) for ordered k-port path-cover counts (empty ports allowed). For defect degree 0, the only gcd is 1. For positive defect degree up to three the possibilities are:

| r | s | all values of g(T) |
|---:|---:|---|
| 1 | 1 | 3 |
| 1 | ≥2 | 1, 3 |
| 2 | 1 | 1, 3, 15 |
| 2 | ≥2 | 1, 3, 9, 15 |
| 3 | 1 | 1, 3, 5, 7, 9, 15, 63 |
| 3 | 2 | 1, 3, 5, 7, 9, 15, 21, 45, 63, 315 |
| 3 | ≥3 | 1, 3, 5, 7, 9, 15, 21, 27, 45, 63, 315 |

The table is for arbitrary tournaments at the listed r,s, not only strong ones.

## Why this is a finite classification despite arbitrary order

In the [Rédei–Berge defect expansion](https://arxiv.org/abs/2307.05569), a packing of directed odd cycles contributes (2^{#mathrm{cycles}}k^{n-sum(ell-1)}). Thus (P_k=k^sF(k^2)), with monic (F) of degree (r). Condensation components of a tournament are linearly ordered, and a directed cycle lies entirely within one component. Consequently the polynomials (P) multiply across components, and (r,s) add. A singleton contributes just (k). A nontrivial strong component of size (m) contains cycles of every length from 3 to (m), by [the classical tournament pancyclicity theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D7CCBE66AB073F90F771D1CD3CD08/S0008439500052875a.pdf) (another link to the [published note](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D7CCBE66AB04F3F1B2854EBBB590000/S0008439500052875a.pdf) is not needed for the computation). Its longest odd cycle therefore forces (mle2r+2), so the component list for (rle3) stops at 8. Also the nontrivial components use (sle2r) in total. This isolates arbitrarily many transitive filler vertices without assuming any particular gcd-multiplication rule.

This is a concrete triangle-to-pentagon comparison in the defect book: two disjoint directed triangular faces and one directed pentagonal face both spend four coordinates, but their terms carry weights four and two respectively. The square and hexagonal tiling faces themselves are even, so neither contributes as an odd-cycle term. The pentagon can be an actual dodecahedral face. These are tests on the cycle contribution, not identifications of the planar tilings or Platonic graphs with tournaments; the tournament chords and its other cycles still matter for the gcd.

## Exact census and the stable tail

Generate unlabeled tournaments by adding one vertex to each smaller representative with every pattern of outgoing arcs, then canonically relabel. The replay first refines invariant colors (outdegree and repeated out-neighbor color counts), then minimizes the edge mask over all orders within the final color classes. Every isomorphism preserves those ordered classes, and matching minima give an actual isomorphism. The unlabeled / strong totals at sizes 3,4,5,6,7,8 are respectively ((2,1),(4,1),(12,6),(56,35),(456,353),(6880,6008)).

For each strong representative of order at most 8, the path endpoint DP computes (H=P_1) and (P_2=sum_S H(S)H(V\setminus S)). The triangle count fixes the coefficient (2C_3) of (k^{n-2}). For (nle6) this and H determine every coefficient. For (n=7,8) the two remaining coefficients are determined by H and (P_2): their weights at (k=1) coincide, and at (k=2) differ by a factor 4. Keep distinct pairs (size, polynomial) and enumerate unordered products of total defect at most three, with the rest filled by singleton factors k.

For every such product at order (n), (g(T)) is the gcd of its **first n** values at positive integers: the value at zero is zero and ordinary integer finite differences give all later evaluations as integer combinations of those first (n+1) evaluations. Only the odd primes 3,5,7 can occur here by the [unit-square bound](shannon_chan_pak_weighted_square_fixed_divisor_20261210.md) and the oddness of H. After (sge6), all component products are already allowed. The census checks that (v_3(F(1))le5, v_5(F(1)),v_7(F(1))le3) for every product. Thus for such (s), a nonunit input at any tested prime cannot lower the fixed divisor below the valuation already seen at 1. Unit inputs are unaffected by increasing (s). This proves stability forever from the finite table, rather than extrapolating several rows of a computation.

## Extremizers and obstructions

An explicit strong witness for simultaneous 315 is the order-eight tournament with outgoing masks
([4,65,26,99,139,23,181,47]).
Its (F(X)=X^3+28X^2+154X+132), (H=315), and (P_2=5040). In fact (k^2 F(k^2)) has the full odd factorial fixed divisor of (8!). For the larger (3)-power at (r=3,sge3), an ordered sum of three cyclic triangles and (s-3) extra singletons gives (F(X)=(X+2)^3) and gcd 27. The table shows why one cannot simply multiply the individually maximal (3,5,7) valuations. The regular five-vertex tournament with masks [24,17,3,6,12] gives (F(X)=X^2+10X+4) and gcd 15, for either the minimal (s=1) or any singleton padding.

One useful diagnostic for the missing (3^4): writing (F(1+3z)) and taking its second finite difference shows (2 C_3+3equiv0mod9) would be necessary, hence (C_3equiv3mod9). The census gives the stronger simultaneous coefficient obstruction. The gap here is specifically at fixed defect; it does not contradict prime-by-prime extremality if the tournament is allowed to choose its own defect.

## Standalone exact replay

```js
function canon(out){
 const n=out.length;let color=out.map(v=>{let k=0;for(;v;v&=v-1)k++;return k});
 for(;;){const oldSize=new Set(color).size;const sig=out.map((v,i)=>{const b=new Array(n).fill(0);for(let j=0;j<n;j++)if(v>>j&1)b[color[j]]++;return color[i]+":"+b.join(",")});const keys=[...new Set(sig)].sort();color=sig.map(t=>keys.indexOf(t));if(keys.length===oldSize)break;}
 const groups=[];for(let i=0;i<n;i++)(groups[color[i]]??=[]).push(i);
 let min=2**(n*(n-1)/2);const order=[];
 function visit(g,unused){if(g===groups.length){let w=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(out[order[i]]>>order[j]&1)w+=2**k;if(w<min)min=w;return;}
  if(!unused.length){visit(g+1,groups[g+1]??[]);return;}
  for(let i=0;i<unused.length;i++){order.push(unused[i]);visit(g,unused.filter((_,j)=>i!==j));order.pop();}
 }
 visit(0,groups[0]);return min;
}
function from(n,x){const a=Array(n).fill(0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(x>>k&1)a[i]|=1<<j;else a[j]|=1<<i;return a;}
function isStrong(out){const n=out.length;for(let s=0;s<n;s++){let now=1<<s;for(let i=0;i<n;i++){const old=now;for(let j=0;j<n;j++)if(now>>j&1)now|=out[j];if(now===old)break;}if(now!==(1<<n)-1)return false;}return true}
function profile(out){
 const n=out.length,M=1<<n, ends=new Int32Array(n*M),h=new Int32Array(M),inc=new Int32Array(n);h[0]=1;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(out[i]>>j&1)inc[j]|=1<<i;
 for(let s=1;s<M;s++)for(let z=s;z;z&=z-1){const v=31-Math.clz32(z&-z),t=s^(1<<v);let a=0;if(!t)a=1;else for(let y=t&inc[v];y;y&=y-1)a+=ends[t*n+31-Math.clz32(y&-y)];ends[s*n+v]=a;h[s]+=a;}
 let P2=0;for(let i=0;i<M;i++)P2+=h[i]*h[M-1-i];let t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){let a=out[i]>>j&1,b=out[j]>>k&1,c=out[k]>>i&1;if(a===b&&b===c)t++;}
 const H=h[M-1],x=2*t,y=H-1-x;
 const F=n<=6?[y,x,1]:[y-(P2/2**(n-6)-64-16*x-y)/3,(P2/2**(n-6)-64-16*x-y)/3,x,1];while(!F[0])F.shift();
 if(F.some(x=>x<0||!Number.isInteger(x)))throw Error("profile");
 const r=F.length-1,s=n-2*r;return {F,n,r,s,H,P2,out};
}
let masks=new Set([0]),C=new Map(),summary=[];
for(let n=2;n<=8;n++){
 let next=new Set();for(const x of masks){const o=from(n-1,x);for(let b=0;b<(1<<(n-1));b++){let out=o.slice();for(let i=0;i<n-1;i++)if(!(b>>i&1))out[i]|=1<<(n-1);out.push(b);next.add(canon(out));}}
 masks=next;let strong=0;for(const x of masks){let out=from(n,x);if(!isStrong(out))continue;strong++;let a=profile(out);C.set([a.n,a.F.join()].join(";"),a);}
 summary.push([n,masks.size,strong]);
}
const cat=[...C.values()];const gcd=(a,b)=>b?gcd(b,a%b):a;
const cat=[...C.values()]; let prod=[[],[],[],[]];
const times=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
function gen(pos,r,s,F,seq){if(r>0)prod[r].push({r,s,F,seq});for(let j=pos;j<cat.length;j++){let a=cat[j];if(a.r+r<=3)gen(j,a.r+r,a.s+s,times(F,a.F),[...seq,j]);}}
gen(0,0,0,[1],[]);
function val(x,p){let r=0;for(;x%p===0;x/=p)r++;return r}
const v=(a,p)=>a.reduce((z,x)=>z*(p*p)+x,0);
const ev=(F,k)=>F.slice().reverse().reduce((z,c)=>z*k*k+BigInt(c),0n);
function gd(a,b){return b?gd(b,a%b):a;}
const expected=[
 [[],[3],[1,3]],
 [[],[1,3,15],[1,3,9,15]],
 [[],[1,3,5,7,9,15,63],[1,3,5,7,9,15,21,45,63,315],[1,3,5,7,9,15,21,27,45,63,315]]
];
if(JSON.stringify(summary)!==JSON.stringify([[2,1,0],[3,2,1],[4,4,1],[5,12,6],[6,56,35],[7,456,353],[8,6880,6008]]))throw Error("census");
if(cat.length!==1722)throw Error("profile count");
const maxv=[0,0,0];
for(let r=1;r<=3;r++)for(let s=1;s<=6;s++){
 let ds=new Set();
 for(const z of prod[r])if(z.s<=s){
  let H=z.F.reduce((a,b)=>a+b,0),g=0n;
  for(const [i,p] of [3,5,7].entries())maxv[i]=Math.max(maxv[i],val(H,p));
  for(let k=1n;k<=2*r+s;k++)g=gd(g,k**BigInt(s)*ev(z.F,k));ds.add(Number(g));
 }
 let result=[...ds].sort((a,b)=>a-b),want=expected[r-1][Math.min(s,expected[r-1].length-1)];
 if(JSON.stringify(result)!==JSON.stringify(want))throw Error([r,s,result,want]);
}
if(maxv.join()!=="5,3,3")throw Error("stable range");
console.log(summary,cat.length,maxv);
```

Next: replace the remaining (r=3) enumeration by a structural exclusion of the required simultaneous low-cycle congruences. The component reduction applies at every fixed (r), but the number of strong component types grows quickly past eight vertices.
