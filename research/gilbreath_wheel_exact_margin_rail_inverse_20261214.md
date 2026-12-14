# The wheel inverse with an exact margin, not a threshold

Euler's disjoint-span inverse and [Ramanujan's linear two-slope sweep](https://github.com/eliottcassidy2000/math/blob/9b3757e4d413f2db1cabed7d07143fc603b85877/research/ramanujan_gilbreath_multi_span_symbolic_radius_envelopes.md) give the largest attainable margin. Here we instead prescribe the **exact** sum of signed plus totals; neither that envelope nor the min/max pair is sufficient. The state is a union of W-step intervals, with a polynomial-size parametric description despite exponentially many choices of a span state. This combines the disjoint slope method with the exact-rail information in [Shannon's laminar fixed-span decoder](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md). The symbolic theorem here treats disjoint spans and one global exact quota, not all nested quotas.

**Missing value example.** Use two disjoint spans, each with half-gaps (1,5), signs (+,-), initial label 1, and a mod-3 wheel excluding residue 0. Both fixed spans have full length 12. At radius 4 each span's possible plus perturbations are {1,2,4}. Their sums are {2,3,4,5,6,8}. The missing 7 lies strictly between the extrema. The separately computed per-span feasible rails must be retained until the quota is imposed.

## Exact parametric decoder

Fix the shared missing wheel residues. Write the upper phase radius of block q as Wq+W-1. As in [Kaczynski's method](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md), split q at physical saturation events and run the four-interval Pareto DP at the start of each sector. For each span and each final state, label its four affine expressions L+, -U-, U+, -L-. Filter out incompatible final residues. The exact plus rail is [max(L+,-U-), min(U+,-L-)] on its marked residue. Dropping dominated states with identical lower endpoints is safe for this entire set, not just for its maximum. The append-and-prune argument requires only equality of the prefix phase and containment on both partial rails. Within each sector the slopes for each of the original four endpoints are common to the states, so this pruning remains valid.

Isolate all pairwise crossings **within each state**, not between states. There are at most six crossing events per state before rounding and O(1) integer cuts per crossing. This gives O(S+1) sub-sectors from S states, over all spans in one physical sector. On each sub-sector each state exports either no rail or one rail with fixed residue and affine endpoints. Integer ties may be cut off as singleton sub-sectors. For an aggregate of spans, add the respective lower and upper endpoints and slopes. This is exact by addition of complete rails, and does not presume the union across choices of state is convex. Merge identical quadruples (lower, upper, lower slope, upper slope), with endpoints evaluated at the *start of the sub-sector*. The residue is exactly the lower endpoint mod W and cannot change within a sub-sector. Backtracking still recovers an actual role assignment under the wheel.

**Polynomial bound:** at a sub-sector start in a span of length r_j, each rounded group endpoint differs by at most r_j(W-1) from its unrounded physical counterpart. Taking max or min preserves that bound. For an aggregate of spans these uniform reference endpoints add, so the range width of each aggregate endpoint is at most 2r(W-1), for total driver count r. Each aggregate slope is a multiple of W in [-rW,0] or [0,rW]. The number of aggregate quadruples is O((1+rW)^2(r+1)^2), also when the gaps or the first successful radius are arbitrarily large. Iterating span sets and merging gives a polynomial number of arithmetic operations in r and the numerical W, using this count and the per-layer four-interval decoder bound. No scan of the gap or radius magnitude enters. For the desired exact total T discard rails of the wrong residue and solve the two affine inequalities lower(q) <= T <= upper(q). Their first common integer q in the sub-sector is closed-form. Minimize over states, sub-sectors and wheel choices. Feasibility is monotone in k even for equality of T, so after finding the first top-phase block refine within it by O(log W) fixed-radius decisions. A band of allowed values or a fixed residue constraint on T can instead be intersected by ordinary CRT and interval comparison at fixed radius.

The proof preserves a discrete lattice phase separately from continuously varying real-affine bounds. This is a concrete model of when marked phase must survive interval gluing. It is not an absolute shtuka, a prime-realization theorem, or a proof of Gilbreath.

## Exact replay

In 1,224 randomly sampled small instances with one missed residue and 2--4 fixed spans, the symbolic minimum block agrees with exhaustive positive compositions. There were 233 feasible instances, 60 first feasible after block zero. The replay permits negative as well as positive exact margins.

```js

const mod=(x,m)=>(x%m+m)%m;
function dp(d,s,W,m,k,h){
 let P=[[0,0,0,0]];
 for(let j=0;j<d.length;j++){
  h+=2*d[j];const M=new Map(),lo=Math.max(-k,1-d[j]);
  for(const x of P)for(let r=0;r<W;r++){
   const l=lo+mod(r-lo,W),u=k-mod(k-r,W);if(l>u)continue;
   const z=x.slice(),i=s[j]>0?0:2;z[i]+=l;z[i+1]+=u;
   if(mod(h+2*(z[0]+z[2]),W)===m)continue;
   const key=[z[0],z[2]].join(),f=M.get(key)||[];
   if(f.some(y=>y[1]>=z[1]&&y[3]>=z[3]))continue;
   M.set(key,f.filter(y=>y[1]<z[1]||y[3]<z[3]).concat([z]));
  }
  P=[...M.values()].flat();
 }return P.filter(x=>mod(x[0]+x[2],W)===0);
}

function exact(D,S,W,m,T,h0){
 if(mod(h0,W)===m)return Infinity;
 const sum=d=>d.reduce((x,y)=>x+y,0),V=Math.max(...D.map(sum)),Q=Math.floor(V/W);
 const sectors=[...new Set([0,Q+1,...D.flatMap(d=>d.map(x=>Math.max(0,Math.ceil((x-W)/W)))).filter(x=>x<=Q)])].sort((a,b)=>a-b);
 for(let j=0;j+1<sectors.length;j++){
  const q=sectors[j],k=W*q+W-1,len=sectors[j+1]-q;let h=h0;
  const Z=D.map((d,i)=>{
   const s=S[i],w=[0,0,0,0];
   for(let z=0;z<d.length;z++){const a=s[z]>0?0:2;w[a]-=d[z]-1>k?W:0;w[a+1]+=W;}
   const B=dp(d,s,W,m,k,h).map(([L,U,M,V])=>[[L,w[0]],[-V,-w[3]],[U,w[1]],[-M,-w[2]]]);h+=2*sum(d);return B;
  });
  const cuts=[0,len];
  for(const B of Z)for(const a of B)for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   if(a[i][1]===a[j][1])continue;
   const c=Math.ceil((a[j][0]-a[i][0])/(a[i][1]-a[j][1]));
   for(const z of [c,c+1])if(0<z&&z<len)cuts.push(z);
  }
  const E=[...new Set(cuts)].sort((a,b)=>a-b);
  for(let j=0;j+1<E.length;j++){
   const z=E[j],e=E[j+1];
   const C=Z.map(B=>B.flatMap(b=>{
    const [[l,a],[m,c],[u,d],[v,f]]=b.map(([x,y])=>[x+y*z,y]);
    const [L,A]=(l>m||(l===m&&a>c))?[l,a]:[m,c];
    const [U,B]=(u<v||(u===v&&d<f))?[u,d]:[v,f];
    return U<L||(e>z+1&&U===L&&B<A)?[]:[[L,U,A,B]];
   }));
   if(C.some(a=>!a.length))continue;
   let P=[[0,0,0,0]];
   for(const Cj of C){const M=new Map();for(const a of P)for(const b of Cj){const t=a.map((x,i)=>x+b[i]);M.set(t.join(),t);}P=[...M.values()];}
   let b=Infinity;
   for(const [L,U,A,B] of P)if(mod(T-L,W)===0){
    const v=Math.max(0,L>T?(A===0?Infinity:Math.ceil((L-T)/(-A))):0,
                      U<T?(B===0?Infinity:Math.ceil((T-U)/B)):0);
    b=Math.min(b,z+v);
   }
   if(b<e)return q+b;
  }
 }
 return Infinity;
}
function brute(D,S,W,m,T,h0){
 if(mod(h0,W)===m)return Infinity;
 const sum=d=>d.reduce((x,y)=>x+y,0),max=Math.max(...D.map(sum));
 for(let k=0;k<=max;k++){
 let P=new Set([0]),h=h0;
 for(let t=0;t<D.length;t++){
  const d=D[t],s=S[t],n=d.length,M=new Set(),H=[h];for(const x of d)H.push(H.at(-1)+2*x);
  function f(i,c,a){
   if(i===n){if(c===0)M.add(a);return;}
   for(let j=Math.max(1-d[i],-k);j<=k;j++){
    if(H[i+1]+2*(c+j)>H[n]||mod(H[i+1]+2*(c+j),W)===m)continue;
    f(i+1,c+j,a+(s[i]>0?j:0));
   }
  } f(0,0,0);P=new Set([...P].flatMap(x=>[...M].map(y=>x+y)));h=H[n];
 }
 if(P.has(T))return Math.floor(k/W);
 }return Infinity;
}
let seed=78119;const rnd=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let sol=0,late=0;
for(let k=0;k<1224;k++){
 const D=Array.from({length:2+rnd(3)},()=>Array.from({length:1+rnd(3)},()=>1+rnd(14)));
 const S=D.map(d=>d.map(()=>rnd(2)?1:-1)),W=[3,5,7,11][rnd(4)],m=rnd(W),T=rnd(35)-17,h=rnd(W);
 const a=exact(D,S,W,m,T,h),b=brute(D,S,W,m,T,h);
 if(a!==b)throw Error(JSON.stringify({D,S,W,m,T,h,a,b}));
 if(Number.isFinite(a)){sol++;if(a)late++;}
}
console.log({tests:1224,sol,late});

```
