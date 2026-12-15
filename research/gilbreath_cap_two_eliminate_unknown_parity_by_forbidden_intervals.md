# Unknown parity at cap two: at most n forbidden intervals

This extends the [fixed-parity elimination](https://github.com/eliottcassidy2000/each-problem/blob/8b120796ae8445e89db7f5a5f2224889a3741239/gilbreath/cap-two-fixed-parity-global-pascal-screen.md), not the unproved prime ceiling. Let a length-n seed have values in {0,1,2}, with arbitrary nonempty masks there and throughout its finite difference triangle. Project the solutions onto their unknown seed parity p. The exact projection has **one local test per screened cell plus at most n positive interval clauses**. No 0/2 choice survives in the projection.

## Local tests

At a cell with full source interval J and Pascal linear form L_J, the height has parity L_J(p). If J contains an odd seed its exact height is L_J(p). Indeed this holds at depth zero; two mixed parents are binary by induction, and if only one parent is mixed, its single odd source is at the exposed endpoint, so that parent's value is 1. Its distance to a value in {0,1,2} is then binary. On an all-even hull the height is 2 L_J(e), where the seed heights are 2e on J.

For a mask M the local test is: if L_J(p)=1, require 1 in M; otherwise accept locally if 0 is in M, or if 2 is in M and J is all even. For instance mask {1,2} contributes implications p_j => L_J(p)=1 for j in J. A local test alone does not certify that the hidden bits e exist.

## Eliminate every hidden bit at once

For any interval I, gather the equations from all cells whose source intervals are contained in I, as if I were all even. Intersect each mask with {0,2}. Empty intersection is an impossible equation; a singleton {2b} contributes L_J(e)=b; otherwise it contributes nothing. Call I forbidden when this common system is inconsistent. The family is upward closed for interval containment. For every inclusion-minimal forbidden interval add the clause "at least one p_j=1 inside this interval."

Necessity follows by restricting a genuine seed to any all-even interval. For sufficiency, take the maximal all-even runs of a parity word satisfying the clauses and local tests. Each run has a consistent system: an inconsistent run would contain a minimal forbidden interval. Solve each independently, set odd seeds to 1, and use the hull law to verify the mixed cells. Every even cell has its whole source interval in exactly one such run, so its mask was checked in that run's system. This also recovers a coherent seed for any accepted parity word; adding a target mask and recompiling tests any proposed target value.

Minimal forbidden intervals form an inclusion antichain, so they have distinct left and right endpoints; there are at most n. For each left endpoint i find the first forbidden right endpoint j(i), or infinity. The j(i) are nondecreasing because deleting the first position only deletes equations. A two-pointer scan uses O(n) consistency calls: advance the right pointer on consistent tests, advance the left pointer after each first failure, and for repeated finite j keep only its last left endpoint. Each query is ordinary binary elimination, optionally returning the XOR of equations proving its failure. This is a polynomial-size reduction and a polynomial-time lift test for a proposed parity, **not** a claim that the resulting Boolean system can always be solved in polynomial time.

## Hostile pair and replay

Seed masks {1,2} and {0,1}, with apex mask {0,1}, leave every parity word locally. The all-even choice forces seed (2,0), so its apex violates the mask. The sole forbidden interval is the two-position hull; it removes 00 and leaves {01,10,11}. This is not affine, so pure Gaussian elimination in parity alone (even with auxiliary linear variables) cannot express the projection in general.

Replay: 1,120 screened triangles of lengths 1 through 7, all 40,640 parity decisions cross-checked against direct ternary-seed enumeration. The replay uses short machine bit masks; the argument has no length restriction. The prime application would still require a certified cap of two across the whole seed hull.

```js
function cone(a){const B=[];while(a.length){B.push(a);a=a.slice(1).map((b,i)=>Math.abs(b-a[i]));}return B}
function cells(S){return S.flatMap((R,t)=>R.map((m,i)=>({i,j:i+t,m,idx:R.length})))}
function reduction(S){const n=S[0].length,C=cells(S);
function par(p,i,t){let x=0;for(let k=t;;k=(k-1)&t){x^=p[i+k];if(!k)return x}}
function consistent(s,e){const piv=new Map();for(const {i,j,m} of C){if(i<s||j>e)continue;const a=m&5;if(!a)return false;if(a===5)continue;let row=0,b=a===4?1:0,t=j-i;for(let k=t;;k=(k-1)&t){row^=1<<(i+k);if(!k)break;}while(row){const q=row&-row;if(!piv.has(q)){piv.set(q,[row,b]);break}const [R,B]=piv.get(q);row^=R;b^=B}if(!row&&b)return false}return true}
const minimal=[];let j=0;
for(let i=0;i<n;i++){j=Math.max(j,i);while(j<n&&consistent(i,j))j++;if(j===n)break;if(minimal.at(-1)?.[1]===j)minimal.pop();minimal.push([i,j]);}
return p=>{for(const {i,j,m} of C){const u=par(p,i,j-i);if(u){if(!(m&2))return false}else if(!(m&1)&&(!(m&4)||p.slice(i,j+1).some(Boolean)))return false}return minimal.every(([i,j])=>p.slice(i,j+1).some(Boolean))}
}
let seed=1023;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>11)%n}
let boards=0,decisions=0;for(let n=1;n<=7;n++){for(let b=0;b<160;b++){const S=Array.from({length:n},(_,t)=>Array.from({length:n-t},()=>rnd(7)+1));const f=reduction(S),G=new Set();for(let z=0;z<3**n;z++){let x=z;const a=Array.from({length:n},()=>{const v=x%3;x=Math.floor(x/3);return v});if(cone(a).every((R,t)=>R.every((v,i)=>S[t][i]&(1<<v))))G.add(a.reduce((w,v,i)=>w|((v&1)<<i),0));}
for(let k=0;k<2**n;k++){const p=Array.from({length:n},(_,i)=>(k>>i)&1);if(f(p)!==G.has(k))throw Error(JSON.stringify({S,k}));decisions++;}
boards++}}
console.log({boards,decisions});
```
