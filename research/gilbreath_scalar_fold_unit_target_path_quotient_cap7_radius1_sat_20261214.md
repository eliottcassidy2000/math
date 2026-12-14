# A path-quotient scalar fold can encode SAT at radius one and cap seven

The [comb construction](gilbreath_scalar_fold_cap15_comb_pathwidth_two_sat_20261214.md) still had a bit leaf at every site. Here every reference and edited half-gap, and every scalar height, is at most **7**; the seed and radius are **1**, the wheel is **3**, and the simple quotient is a **path**. It is NP-complete to hit scalar output 1 with exact span locks in this restricted synthetic class. The drive sequence includes repeated traversals; a path-shaped quotient is not a bounded chronological frontier. Nothing here realizes the right-edge drivers from consecutive primes.

## A bit on a traversable edge subdivision

Use the quotient path H_0,X_0,H_1,X_1,...,X_(n−1),H_n. The initial perturbation at H_0 is zero. As in the [two-stay wheel-pin construction](https://github.com/eliottcassidy2000/abstract-structures/blob/3fafacbaf3ff87604af286017cd962978e6d08bc/abstract-concepts/gilbreath-one-exact-margin-clique-constant-wheel-radius.md), anchor the reference label at 7 and put a baseline (2,1) pair of zero-edit stays at every H_i. The root pins the omitted class to 0 and all hubs have perturbation divisible by 3. First visit the whole path left to right with baseline (2,4) on each hub–bit–hub segment (and the hub pins). The distance in perturbation between adjacent hubs is at most 2 by radius 1, so the hubs all have perturbation zero. The reference phase at a bit site is 2; with integer radius 1 the bit perturbation could be −1,0,1, but −1 hits the omitted class. Hence it is b=0 or 1. All later visits to each name are exact copies enforced by zero-total span locks. Thus a bit excursion from a hub has edited drivers (a+b,c−b), provided a≡2, c≡1 mod 3; both are positive in the gadgets. It may return to the same hub or go through to the other one. All hubs start their gadgets at reference phase 1. A fixed stay of size 3 or 6, or a fixed pair whose baselines are 2 then 1 modulo 3, preserves that phase and avoids 0. The guard finishes at H_n. Use six or seven copies of its fixed (2,1) stay pair to reset scalar height to 0: the map subtracts 3 above 2 and then alternates 0/1. The total edit in this prefix is zero, so the required final even parity is known before choosing the number of reset pairs.

## One word transports and tests

Write E_b for the excursion (5+b,7−b), A for fixed stays (2,4), and C for fixed stay 6. On heights 0 through 4, E_0 adds 2 and E_1 is the identity. Across a bit site, transport the current height using the word E_b C E_b C. Make the first excursion go through to the next hub; the second returns to that same hub. For b=0, the two +2 translations cancel under the reflections about 6; for b=1 both excursions act as identities on the relevant 0 through 6 range, so 6 reflects twice. Thus the whole word moves in either direction across the site without changing the height at a gadget boundary.

On states (dead, live-unsatisfied, live-satisfied)=(2,0,4), a **positive** literal uses E_b A E_b C, and a **negative** literal uses E_b C A E_b C A; stay at the same hub throughout each literal. Substitution gives the identity if the literal is false, and (2,4,4) if true. Visit the hub immediately left of the requested bit using the neutral words. The fixed-stay clause reset (5,4,3) maps (2,0,4) to (2,2,0), so death is absorbing at clause boundaries. The final fixed pair (2,3) maps 0 to 1 and 2 to 3, with reference phases 1→2→2. This verifies both directions of the 3-SAT reduction using only actual absolute subtraction. The number of navigation steps is polynomial. All fixed wheel labels, reference drivers, edited drivers, and scalar updates are checked locally; local heights and drivers never exceed 7, even though absolute reference labels accumulate with length.

The finite-state transport is a reinforced version of the [Paley-27 operation-specific phase budget](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c): phase at a hub and the state of its fold are different registers, and the navigation word preserves both. The bit on the subdivision uses [guarded Fibonacci spelling](https://github.com/eliottcassidy2000/math/commit/97515b351557658eb505969130dba85fed8e9cea)'s idea of separating symbol from separator. The distinction between path quotient and chronological lock width echoes [the marked Darby star](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf): the same locations look local in one geometry and coordinate distant roles in another.

## Replay

All 2,048 assignment/formula cases, plus literal and transport transition checks. The replay checks the actual abstract path edges, wheel, cap, and radius, not just final truth values.

```js
const mod=x=>(x%3+3)%3, F=(h,D)=>D.reduce((h,d)=>Math.abs(h-d),h);
const pos=[[5,7],[2,4,0],[5,7],[6]],neg=[[5,7],[6],[2,4,0],[5,7],[6],[2,4,0]];
function L(G,h,x){return F(h,G.flatMap(z=>z.length===2?[z[0]+x,z[1]-x]:z.slice(0,z.length===3?2:1)));}
for(const h of [0,2,4])for(const x of [0,1])for(const p of [0,1]){
 if(L(p?pos:neg,h,x)!==(h===0&&Boolean(x)===Boolean(p)?4:h))throw Error("literal");
 if(F(h,[5+x,7-x,6,5+x,7-x,6])!==h)throw Error("navigation");
}
function make(n,clauses){
 let t=[{v:0,d:0}],hub=n;
 function add(v,d){t.push({v,d});}
 function pin(v){add(v,2);add(v,1);}
 pin(0);
 for(let u=0;u<n;u++){add(n+1+u,2);add(u+1,4);pin(u+1);}
 let parity=t.reduce((s,j)=>s+j.d,0)%2;
 for(let i=0;i<6+1-parity;i++)pin(hub);
 function loc(bits){return n+1+bits;}
 function travel(v){
  while(hub!==v){
   const w=hub+Math.sign(v-hub),X=loc(Math.min(w,hub));
   add(X,5);add(w,7);add(w,6);add(X,5);add(w,7);add(w,6);hub=w;
  }
 }
 for(const c of clauses){
  for(const [v,p] of c){travel(v);
   for(const z of p?pos:neg){
    if(z.length===2){add(loc(v),z[0]);add(v,z[1]);}
    else{add(v,z[0]);if(z.length===3)add(v,z[1]);}
   }
  }
  add(hub,5);add(hub,4);add(hub,3);
 }
 add(hub,2);add(hub,3);
 return t;
}
function play(t,A){
 let h=1,l=7,z=0;
 for(const {d,v} of t.slice(1)){
  const y=v<=A.length?0:A[v-A.length-1],g=d+y-z;
  if(g<=0||Math.abs(y-z)>1||g>7)throw Error("gap");
  l+=2*g;z=y;if(mod(l)===0)throw Error("wheel");
  h=Math.abs(h-g);if(h>7)throw Error("cap");
 }
 return h===1;
}
let comparisons=0,solvable=0;
const pool=Array.from({length:8},(_,k)=>Array.from({length:3},(_,i)=>[i,Boolean(k>>i&1)]));
for(let M=0;M<256;M++){
 const clauses=pool.filter((_,j)=>M>>j&1),t=make(3,clauses);let yes=false;
 const edges=new Set(t.slice(1).map((v,j)=>[v.v,t[j].v].sort((a,b)=>a-b).join(",")).filter(p=>p[0]!==p[2]));
 if(String([...edges].sort())!=="0,4,1,4,1,5,2,5,2,6,3,6")throw Error("path");
 for(let a=0;a<8;a++){
  const x=Array.from({length:3},(_,i)=>a>>i&1);
  const value=clauses.every(c=>c.some(([v,p])=>Boolean(x[v])===p));
  if(play(t,x)!==value)throw Error("SAT mismatch");
  comparisons++;yes||=value;
 }
 solvable+=yes;
}
console.log({comparisons,solvable});
```
