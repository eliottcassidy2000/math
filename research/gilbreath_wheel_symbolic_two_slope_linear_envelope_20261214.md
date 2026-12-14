# One linear list of breakpoints for the disjoint-span wheel inverse

Scope: exact minimum perturbation radius for a single signed comparison under disjoint fixed landmark spans and a prescribed finite wheel. Wheel admissibility does not certify consecutive-prime realization or Gilbreath.

## The two-slope reduction

Starting points: [Euler's four-interval decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md), [Kaczynski's Pareto and radius-sector reduction](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md), and [Euler's disjoint-span inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md). The new point is that the line crossings in the last construction need not be generated pairwise.

Fix a common missed residue at each wheel prime, and write the top radius of a wheel block as k = Wq + W - 1. Within a sector of q where the lower-bound saturations do not change, a span's final Pareto state has four affine endpoints L+, U+, L-, U-. Their slopes are common to all states of that span. This retains exact fixed-span sums: the plus total belongs to the intersection of the two W-rails [L+,U+] and [-U-,-L-]. After checking the total residue, the two rails are the same, so nonempty intersection is exactly the four lower-versus-upper inequalities. The lower slopes are nonpositive, upper slopes nonnegative. Hence the state activates at a single integer cutoff (possibly never). Its best plus total thereafter is min(U+,-L-); there is no extra rounding because both endpoints belong to the same rail.

**Theorem.** For S final states of a single span in a radius sector, the optimum envelope has O(S) integer affine pieces, constructible in O(S log(S+1)) arithmetic operations given those states. For several disjoint spans, with S now the total number of final states across them, the summed envelope has O(S) pieces and the first winning integer q can be found in O(S log(S+1)) arithmetic operations, after the four-interval decoders, within that sector.

Proof: clip each state by its activation cutoff and by the sector. Split its min of two affine functions into at most two integer intervals. Every resulting line in that span has one of the **same two slopes**, independent of its state. Sort the at most 4S interval start and exclusive-end events. Maintain the greatest active intercept for each slope, with its state witness, by two heaps with lazy expiry. Between consecutive events there are at most two lines left to compare; hence at most one change of winning line on integer q. On a tie assign the point to the increasing-in-difference line; if slopes coincide keep one heap. This gives a piece list with linear total length, even with holes, retained by emitting “infeasible” for uncovered intervals. For several spans sweep the lists together, maintaining the sum of active intercepts, sum of slopes, and number of infeasible spans. Every update is local and every endpoint is from one of the per-span lists. On an interval with all spans feasible solve the one affine threshold inequality exactly, rounding the needed increment up to an integer. At the winner, reconstruct each span from its retained state. All witnesses use the *same* missed residues globally. Neither the number of integer q in a sector nor the absolute driver sizes appear in these arithmetic-operation counts.

The first successful top-phase block still needs refinement inside that block. Ordinary monotone fixed-radius optimization uses O(log W) additional decisions, or only explicit changes of the bounds for fixed prefix phases as in [Euler's radius-phase compression](https://github.com/eliottcassidy2000/math/blob/ef1fe07a2dbf9885ef6878dd0be0316ad97143f4/research/gilbreath_wheel_flow_radius_phase_compression_and_class_census_20261214.md). A retained witness is for a threshold on one signed comparison, not for agreement of several comparison rows simultaneously. The two-slope envelope does not remove numerical dependence on W in the DP.

## Replay

The direct replay below builds the same linear piece lists by scanning active segments between events, rather than implementing heaps. This checks the envelope identity and the symbolic inverse, not the optimized runtime. It agrees with positive-composition enumeration on 1,560 exact disjoint-span instances: 286 feasible, 97 of them first feasible beyond the initial wheel block. These are arithmetic-model instances.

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
function segments(d,s,W,m,q,len,h){
 const k=W*q+W-1;
 const w=[0,0,0,0];
 for(let i=0;i<d.length;i++){const j=s[i]>0?0:2;w[j]-=d[i]-1>k?W:0;w[j+1]+=W;}
 const O=[];
 for(const [L,U,M,V] of dp(d,s,W,m,k,h)){
  const A=[[L,w[0]],[-V,-w[3]]], B=[[U,w[1]],[-M,-w[2]]];let a=0;
  for(const [x,u] of A)for(const [y,v] of B)if(x>y)a=Math.max(a,u===v?Infinity:Math.ceil((x-y)/(v-u)));
  for(let i=0;i<2;i++){
   const [x,u]=B[i],[y,v]=B[1-i];let lo=a,hi=len-1;
   if(u===v){if(x>y)continue;}
   else if(u>v)hi=Math.min(hi,Math.floor((y-x)/(u-v)));
   else lo=Math.max(lo,Math.ceil((x-y)/(v-u)));
   if(lo<=hi)O.push([lo,hi,x,u]);
  }
 }
 // Half-open segment events; tied candidate lines are harmless.
 return O;
}
function solve(D,S,W,m,T,h0=0){
 if(mod(h0,W)===m)return Infinity;
 const sum=d=>d.reduce((x,y)=>x+y,0), vmax=Math.max(...D.map(sum)), Q=Math.floor(vmax/W);
 const cuts=[...new Set([0,Q+1,...D.flatMap(d=>d.map(x=>Math.max(0,Math.ceil((x-W)/W)))).filter(x=>x<=Q)])].sort((a,b)=>a-b);
 for(let k=0;k+1<cuts.length;k++){
 const q=cuts[k],len=cuts[k+1]-q;let h=h0;
 const A=D.map((d,i)=>{const a=segments(d,S[i],W,m,q,len,h);h+=2*sum(d);return a;});
 const E=[...new Set([0,len,...A.flatMap(a=>a.flatMap(([s,t])=>[s,t+1]))])].sort((a,b)=>a-b);
 for(let j=0;j+1<E.length;j++){
  const z=E[j],Y=A.map(a=>{const mm=new Map();for(const [s,t,x,u] of a)if(s<=z&&z<=t)mm.set(u,Math.max(x,mm.get(u)??-Infinity));return [...mm].map(([u,x])=>[x,u]);});
  if(Y.some(y=>!y.length))continue;
  let F=[z,E[j+1]];
  for(const y of Y)if(y.length===2){const [[x,u],[a,v]]=y;const c=Math.ceil((a-x)/(u-v));for(const b of [c,c+1])if(z<b&&b<E[j+1])F.push(b);}
  F=[...new Set(F)].sort((a,b)=>a-b);
  for(let i=0;i+1<F.length;i++){
   const z=F[i]; let y=0,u=0;
   for(const p of Y){const [a,b]=p.reduce((t,p)=>p[0]+p[1]*z>t[0]+t[1]*z || (p[0]+p[1]*z===t[0]+t[1]*z&&p[1]>t[1])?p:t);y+=a+b*z;u+=b;}
   const x=z+(y>=T?0:u===0?Infinity:Math.ceil((T-y)/u));
   if(x<F[i+1])return q+x;
  }
 }
 }
 return Infinity;
}
function brute(D,S,W,m,T,h0=0){
 if(mod(h0,W)===m)return Infinity;
 let R=[Infinity], h=h0;
 const max=Math.max(...D.map(d=>d.reduce((x,y)=>x+y,0)));
 for(let k=0;k<=max;k++){
 let v=0;h=h0;
 for(let t=0;t<D.length;t++){
  const d=D[t],s=S[t],n=d.length;let M=-Infinity;
  const H=[h];for(const x of d)H.push(H.at(-1)+2*x);
  function f(i,c,a){
   if(i===n){if(c===0)M=Math.max(M,a);return;}
   for(let j=Math.max(1-d[i],-k);j<=k;j++){
    if(H[i+1]+2*(c+j)>H[n]||mod(H[i+1]+2*(c+j),W)===m)continue;
    f(i+1,c+j,a+(s[i]>0?j:0));
   }
  } f(0,0,0);v+=M;h=H[n];
 }
 if(v>=T)return Math.floor(k/W);
 }return Infinity;
}
let seed=78119;const rnd=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let sol=0,wait=0;
for(let k=0;k<1560;k++){
 const D=Array.from({length:2+rnd(3)},()=>Array.from({length:1+rnd(3)},()=>1+rnd(14)));
 const S=D.map(d=>d.map(()=>rnd(2)?1:-1)),W=[3,5,7,11][rnd(4)],m=rnd(W),T=1+rnd(22),h=rnd(W);
 const a=solve(D,S,W,m,T,h),b=brute(D,S,W,m,T,h);
 if(a!==b)throw Error(JSON.stringify({D,S,W,m,T,h,a,b}));
 if(Number.isFinite(a)){sol++;if(a)wait++;}
}
console.log({tests:1560,sol,wait});

```
