# Two anchor windows per nested wheel quota

[Shannon's laminar decoder](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md) checks a fixed radius over all residue words, with a shared sign marking, prescribed totals and local two-sided quotas. [The symbolic endpoint chart](https://github.com/eliottcassidy2000/abstract-structures/blob/f9c23ea7bb91372c7a1a5aa8be67bd2f2f1f8d4f/cards/marked-ray-escape/gilbreath-magnitude-free-laminar-wheel-radius.md) avoids a magnitude search. Here a direct cutoff argument needs only **two short candidate windows per node**, without forming a breakpoint arrangement or following marked state slopes globally. For r drivers and m spans the candidate count is O(m(r+m)), independent of the numerical wheel W; the fixed-radius decoder still depends on W.

At top radius k=Wq+W−1, every one-driver residue rail is nonempty. Fix a whole residue word and shared wheel omission, discarding the word if any phase or span-total residue fails. For analysis evaluate its nested interval formulas even when an intermediate interval would be empty. A direct shell has lower endpoint max(L₊,D−U₋) and upper endpoint min(U₊,D−L₋), where D is its prescribed residual total after subtracting the child totals. Add the matching child lower and upper endpoints respectively, and intersect with the local quota, rounded to the fixed resulting rail. There are just two numerical feasibility tests per span: shell intersection nonempty, and exported interval nonempty. Actual feasibility of the word is equivalent to all tests holding by induction, not merely the root test.

Every lower endpoint is nonincreasing and convex in q; every upper endpoint is nondecreasing and concave. Indeed the rounded direct lower endpoint is the max of a line of slope −W and a constant, and its upper endpoint is a line of slope W. The rest is sums, max on lowers or min on uppers, negation interchanging the two, and rounding fixed quota endpoints on a fixed rail. Each feasibility slack G=lower−upper is therefore a nonincreasing convex integer sequence, with discrete decrements multiples of W. Write F for the corresponding common formal slack obtained by omitting all rounding even for infeasible words. Induction by the sup-norm bound for max/min gives |G−F|≤B=2(r+m)(W−1) uniformly. This argument works for hypothetical empty intervals too.

**Cutoff lemma.** Put a=min{q≥0:F(q)≤B}. If that set is empty, G never passes. Otherwise G cannot pass before a and G(a)≤2B. If it ever passes after a, every preceding increment of G from a to its first pass is strictly negative: a zero increment of a nonincreasing convex sequence freezes it forever. Every strictly negative increment is at most −W. Thus any finite first pass lies in [a,a+ceil(2B/W)]. Apply this independently to the two formal slacks at every node. For a feasible word its first block is the maximum of its individual cutoffs, and the first block over all feasible words must be in the same union. In particular this doesn't project a two-sided quota to its extrema or let distinct spans choose different omitted classes.

The anchor a itself uses no search on the radius magnitude: start q=0, and if F(q)>B jump by ceil((F(q)−B)/(F(q)−F(q+1))), or return no anchor on a flat step. Convexity shows the jump cannot overshoot, and if F at the new point still exceeds B, the discrete slope has strictly increased. All slopes are multiples of W in [−2Wr,0], so O(r) evaluations suffice per anchor. Each formal evaluation is a tree evaluation. Binary search the sorted candidate union with the ordinary decoder (testing all shared omissions); existence is monotone even for exact local quotas. Then refine the winning residue block using at most O(log W) ordinary radius tests. This is a crossing of a convex numerical zero, not a statement about prime occurrence. It does not settle the arbitrary crossing-lock case with unknown wheel phases.

Replay: 1,200 small nested/sibling comparisons against exhaustive integer-block scans, 471 finite; one nested prescribed-quota example whose exact radius is 10^12 (its first top-radius block is 2·10^11 for W=5). Append the code to the linked Shannon replay's definition of solve (before the old tests).

```js

function inverse(d,s,W,f,root){
 let tests=[],nodes=0;
 function formal(v){
  nodes++;
  const [a,b,T,A,B,ch]=v, kids=new Map(ch.map(c=>[c[0],c]));
  const child=ch.map(formal),D=T-ch.reduce((n,c)=>n+c[2],0);
  let p=[],m=[];
  for(let j=a;j<b;){let c=kids.get(j);if(c)j=c[1];else{(s[j]?p:m).push(d[j]);j++;}}
  const k=q=>W*q+W-1, L=(a,q)=>a.reduce((u,h)=>u+Math.max(-k(q),1-h),0);
  const lo=q=>Math.max(L(p,q),D-m.length*k(q)),hi=q=>Math.min(p.length*k(q),D-L(m,q));
  const lower=q=>Math.max(A,lo(q)+child.reduce((u,c)=>u+c[0](q),0));
  const upper=q=>Math.min(B,hi(q)+child.reduce((u,c)=>u+c[1](q),0));
  tests.push(q=>lo(q)-hi(q),q=>lower(q)-upper(q));return [lower,upper];
 }
 formal(root);let B=2*(d.length+nodes)*(W-1),C=new Set([0]);
 for(const g of tests){
  let q=0;
  for(;;){let v=g(q);if(v<=B){for(let j=0;j<=Math.ceil(2*B/W);j++)C.add(q+j);break;}
   let s=g(q+1)-v;if(!s)break;q+=Math.ceil((v-B)/(-s));}
 }
 const A=[...C].sort((a,b)=>a-b);
 let lo=0,hi=A.length;
 while(lo<hi){let m=(lo+hi)>>1;if(solve(d,s,W*A[m]+W-1,W,f,root).length)hi=m;else lo=m+1;}
 return lo===A.length?Infinity:A[lo];
}
let seed=612029;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let c=0;
for(let i=0;i<1200;i++){
 const n=4+rand(3),W=[3,5,7][rand(3)],d=Array.from({length:n},()=>1+rand(8)),s=d.map(()=>rand(2)),f=[[W,1+rand(W-1)]];
 const x=d.map(v=>Math.max(1-v,rand(13)-6));
 const mk=(a,b,ch)=>{let T=0,p=0;for(let j=a;j<b;j++){T+=x[j];if(s[j])p+=x[j]}return [a,b,T+(rand(7)===0?1:0),p-rand(4),p+rand(4),ch]};
 const ch=i%2?[mk(0,n-1,[mk(1,3,[])])]:[mk(0,2,[]),mk(2,n,[])];
 const root=mk(0,n,ch),H=d.reduce((a,b)=>a+b,root[2]);let b=Infinity;
 for(let j=0;j<=Math.ceil(Math.max(0,H,...d)/W);j++)if(solve(d,s,W*j+W-1,W,f,root).length){b=j;break;}
 const a=inverse(d,s,W,f,root);if(a!==b)throw Error(JSON.stringify({d,s,W,f,root,a,b}));if(a<Infinity)c++;
}
const big=10**12;
const z=inverse([1,big+1,1],[1,0,0],5,[],[0,3,0,big,big,[[0,2,0,big,big,[]]]]);
if(z!==big/5)throw Error(z);
console.log({tests:1200,c,largeRadiusBlock:z});

```
