# A smaller wheel-chain Pareto state, with symbolic radius inversion

[Euler's four-interval chain decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md) replaces enumeration of prefix phases by attainable totals on the plus and minus groups of a marked comparison. Two reductions combine: discard dominated totals, and carry radius slopes once per physical saturation sector rather than calling the fixed-radius decoder repeatedly.

## Drop a factor of the numerical wheel, then prune the frontier

For a residue r_j at a driver whose unrounded physical box is [a_j,b_j], its allowable W-step interval [l_j,u_j] has width either W floor((b_j−a_j)/W) or one W less, whenever nonempty. That follows from moving the lower endpoint by less than W before rounding the upper one. Therefore in one sign group with m_j drivers processed, U−L has **at most m_j+1** possible widths, not O(rW).

For a fixed pair (L_+,L_−), retain only nondominated pairs (U_+,U_−) in the coordinatewise order. A larger pair represents supersets of both attainable rails, with unchanged prefix phase, and every future transition adds the same interval endpoints. It dominates permanently. For each possible U_+ keep only the largest U_−, or vice versa, so at most 1+min(m_+,m_−) survive. The number of pairs of lower sums at a layer is O((1+rW)^2), since each sum differs from the unrounded lower sum by at most r(W−1). The state bound is now **O((1+rW)^2(r+1))** instead of O((1+rW)^4). Downstream reconstruction just saves parent witnesses for retained states. This works within each fixed landmark span as well as on a single span.

## Invert the first radius without a search on its magnitude

For a *single* fixed total span, still fix the missed residue at each wheel prime. The top-phase trick from [radius phase compression](https://github.com/eliottcassidy2000/math/blob/ef1fe07a2dbf9885ef6878dd0be0316ad97143f4/research/gilbreath_wheel_flow_radius_phase_compression_and_class_census_20261214.md) does not need a fixed prefix phase: the union of all allowed phase words is monotone in k, too. First test only k=Wq+W−1. These boxes contain [0,W−1] at every driver, so **every driver residue is already represented**, even in the smallest top-phase box. There are no delayed per-residue feasibility thresholds.

Split integer q into the at most r+1 sectors between physical lower-bound saturations k=d_j−1. In a sector and for every residue choice, each rounded upper endpoint has slope +W in q; a lower endpoint has slope −W if unsaturated, otherwise zero. Hence at each layer the slopes of L_+, U_+, L_−, U_− depend only on the *sign groups and sector*, not on the chosen residue word. Prefix phases and Pareto dominance are unchanged throughout that sector. Run the pruned DP once at its start and attach the common final slopes.

At an end state with compatible total residue zero, the plus total must be on its fixed W-rail and lie in

    [L_+(q),U_+(q)] ∩ [−U_−(q),−L_−(q)] ∩ [T',∞),

where T' is the original margin target rounded up to that rail. Both variable lower bounds are nonincreasing, both upper bounds nondecreasing. The six lower-versus-upper affine inequalities give six explicit lower cutoffs on q, or impossibility for a flat violated inequality. This gives the first q for the state within the sector. Minimize across states, sectors and missed-residue assignments. Only in the winning block is ordinary fixed-k DP called again to refine a, using monotonicity and at most O(log W) radius-phase tests. Thus the inverse uses a polynomial number of arithmetic operations in r and the numerical W, independent of the magnitude of the gaps and of the optimal radius. This argument uses the one-span scalar target; no symbolic multi-span inverse is asserted.

Archive moves: [Chan–Pak span-two Pareto ribbons](https://github.com/eliottcassidy2000/math/blob/8eb4ec73e5d48edcf3d1da32282bd91d89909186/05-knowledge/results/chanpak_near_floor_crossing_20261115/verify_near_floor.py) suggested pruning by the future continuation, [the n=5 transfer trace counterexamples](https://github.com/eliottcassidy2000/math/blob/53290f4f14c223f91fb5ff17844b5289e7544eb8/04-computation/tr_m2_alpha_formula.py) warned against reducing the two sign-group reads to one scalar, and [the Lonely Runner scalar-puncture atlas](https://github.com/eliottcassidy2000/math/blob/5c5056f3eef2f4f583e77bb55fae58a9537661f7/07-reflections/lonely-runner-creative-multiroute-s372.md) suggested treating radius sectors by exact changes rather than scanning each radius. This is an algorithm for wheel-admissible perturbations, not for detecting actual consecutive-prime realizations or solving Chan–Pak.

Replay compares the symbolic first-top-phase result with exact positive-composition enumeration on 1,024 small fixed-span instances, including impossible missed-residue choices. Writing infinity means no wheel-admissible wall move in the tested model.

```js
const mod=(x,m)=>(x%m+m)%m;
function dp(d,sgn,W,a,k){
 let B=new Map([["0,0",[[0,0,0,0]]]]),h=0;
 for(let j=0;j<d.length;j++){
  h+=2*d[j];const C=new Map,lo=Math.max(-k,1-d[j]);
  for(const Y of B.values())for(const x of Y)for(let r=0;r<W;r++){
   const l=lo+mod(r-lo,W),u=k-mod(k-r,W);if(l>u)continue;
   const z=x.slice(),i=sgn[j]>0?0:2;z[i]+=l;z[i+1]+=u;
   if(mod(h+2*(z[0]+z[2]),W)===a)continue;
   const key=[z[0],z[2]].join(),q=C.get(key)||[];
   if(q.some(y=>y[1]>=z[1]&&y[3]>=z[3]))continue;
   C.set(key,q.filter(y=>y[1]<z[1]||y[3]<z[3]).concat([z]));
  }B=C;
 }
 return [...B.values()].flat().filter(x=>mod(x[0]+x[2],W)===0);
}
function first(d,s,W,a,T){
 if(a===0)return Infinity;
 const q0=W-1,h=d.reduce((a,b)=>a+b,0),maxQ=Math.ceil(h/W);
 const starts=[...new Set([0,maxQ+1,...d.map(x=>Math.max(0,Math.ceil((x-1-q0)/W))).filter(x=>x<=maxQ)])].sort((a,b)=>a-b);
 const plus=s.filter(x=>x>0).length;
 for(let i=0;i+1<starts.length;i++){
  const q=starts[i],k=W*q+q0;
  let l1=0,l2=0;
  for(let j=0;j<d.length;j++)if(d[j]-1>k){if(s[j]>0)l1++;else l2++;}
  let best=Infinity;
  for(const [L,U,M,V] of dp(d,s,W,a,k)){
   const lower=[[L,-W*l1],[-V,-W*(s.length-plus)],[T+mod(L-T,W),0]],upper=[[U,W*plus],[-M,W*l2]];
   let jump=0;
   for(const [l,c] of lower)for(const [u,b] of upper)if(l>u)jump=Math.max(jump,b===c?Infinity:Math.ceil((l-u)/(b-c)));
   best=Math.min(best,q+jump);
  }
  if(best<starts[i+1])return best;
 }
 return Infinity;
}
function check(d,s,W,a,T){
 let q=Infinity,n=d.length,x=[0];
 function rec(i,p,k){
  if(i===n){if(x[i]===0&&p>=T)q=Math.min(q,Math.floor(k/W));return;}
  let h=2*d.slice(0,i+1).reduce((u,v)=>u+v,0);
  const upper=d.reduce((a,b)=>a+b,0);
  for(let y=1;y<=upper;y++){
   const z=y-d[i];x[i+1]=x[i]+z;
   if(mod(h+2*x[i+1],W)===a)continue;
   if(h/2+x[i+1]>upper)continue;
   rec(i+1,p+(s[i]>0?z:0),Math.max(k,Math.abs(z)));
  }
 }
 if(a!==0)rec(0,0,0);
 if(first(d,s,W,a,T)!==q)throw Error(JSON.stringify({d,s,W,a,T,q,actual:first(d,s,W,a,T)}));
}
let seed=429;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
for(let i=0;i<1024;i++){
 const n=2+rand(4),W=[3,5,7][rand(3)],d=Array.from({length:n},()=>1+rand(7)),s=d.map(()=>rand(2)?1:-1);
 check(d,s,W,rand(W),1+rand(9));
}
console.log(1024);
```
