# Six alternating circular runs: a semicircle opening and exact first lie budgets

In the [circular interval-report menu](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md), consider six alternating runs. Reports may repeat and are faulted after pooling. There are two batches. With e lies and s marked erasures, write B=2e+s+1.

**A semicircle opening achieves exactly ceil(5B/3)** within the subfamily that repeats one fixed semicircle in the entire opening batch. With s=0 the unrestricted two-batch minima for e=0,1,2,3 are **2,5,9,12**, including the same value when the opening may use arbitrary circular intervals. The exact unrestricted pure-erasure frontier is below; mixed-budget unrestricted equality is not asserted.

## All budgets for the semicircle opening

Use t copies of a single interval of length three. After the batch let h marked erasures have occurred. The lie allowances are constant on both alternating triples. If both survive with allowances a,b, then a+b=2e−t+h. The remaining marked erasures are s−h. Put B'=a+b+s−h+1=B−t.

The exact finishing price on this branch is 3B'. Necessity: sum required Hamming distances around the six neighboring opposite pairs. Four pairs are within triples (two charge 2a+s−h+1, two charge 2b+s−h+1) and two cross the opening cut (each charges B'). Their total is 6B', and each circular interval crosses at most two of the six boundaries. For sufficiency, read each triple's middle singleton with its within-triple multiplicity just given, and read the three-band semicircle B' times. A pair in the same triple with opposite verdict differs on its singleton; a pair across triples differs on all repeats of the semicircle. The counts sum to 3B'.

If just one triple survives, one middle-singleton test repeated 2a+s−h+1 times suffices. More generally the all-clean opening always forces a branch costing at least B: its completely uncharged triple contains an opposite pair, regardless of whether the other triple survives. All finishing branches with just one survivor triple cost at most B.

Both triples can survive exactly when t≤2e+s, by erasing enough opening symbols and dividing the other opening replies between the two sides. Thus the worst total is t+max(B,3(B−t)) for t≤B−1, and t+B otherwise. Minimize over integer t: take t=ceil(2B/3), and the lower bounds t+B and 3B−2t meet up to rounding. The minimum is ceil(5B/3).

## Exact unrestricted pure-erasure frontier

With no lies (e=0, B=s+1), the unrestricted two-batch optimum is

    ceil(3B/2) + [B≡2 (mod 4)].

To prove it, let t opening reports be arbitrary. The least-separated adjacent pair differs on d≤floor(t/3) reports. Erase just those d, if d≤s, and let the other replies match the two candidates. They require B−d further separating reports. Thus the total is at least B+t−floor(t/3). If floor(t/3)>s then t≥3B already costs more than the claimed budget. A second adversary erases **all** opening reports when t≤s; all six runs then survive, and the fixed finish needs 3(B−t) reports, so the total is at least 3B−2t. For t>s this latter bound is weaker than the pair bound anyway. The lower bound is the minimum over t of the maximum of these two expressions.

The matching first bank distributes t reports as evenly as possible among all three diametric semicircle cuts. Its three honest bits distinguish all six runs. If all three cut types are known after the openings, finish for free. If some but not all are known, a known cut places the true run in an alternating triple. Reading that triple's middle singleton B−h times suffices, where h is the number of opening erasures. A missing cut type required at least floor(t/3) erasures, so the total is at most B+t−floor(t/3). If none is known, t opening erasures have occurred and the fixed bank costs exactly 3(B−t), as in the lower bound. This proves the matching minimization. For B=4q+r with r=0,1,2,3, one minimizing t is respectively 3q,3q+1,3q+1,3q+2. The values are 6q,6q+2,6q+4,6q+5. The pure-erasure optimum can beat the repeated *one*-semicircle opening because the identities of erased reports are known.

## Unrestricted exact initial frontier

For e=0 two queries suffice by the theorem and no circular interval equals the whole alternating verdict. For e=1,2,3 the replay enumerates every relevant multiset of first reports from the C(6,2)=15 boundary-pair queries, up to answer complement. For each possible first answer it computes each band's residual allowance. A second batch is valid exactly when it separates each surviving opposite pair i,j at least r_i+r_j+1 times. The exact second-batch feasibility recursion picks an unmet pair and tries any remaining report separating it. This is complete since fixed reports commute and some report must separate the selected pair.

The first-batch enumeration can stop at t=4,6,7 for e=1,2,3 respectively. For e=1 bigger t cannot beat five. For e=2,3, a neighboring pair has first code distance d≤floor(t/3), because all t intervals cross at most two boundaries. If t is smaller than the asserted optimum, d≤2e, so a first reply can split the disagreements between the pair and then require 2e−d+1 more. With larger unenumerated t this lower bound already reaches the asserted optimum.

Historical mechanism checks: the [round-tournament cut isometry](https://github.com/eliottcassidy2000/math/blob/a92c9a600d11d46ad13e3d27cebbcd29db43ac86/05-knowledge/results/round_tournament_weighted_feedback_cyclic_cut_isometry_20261212.md) uses cyclic cut boundaries but a wholly different objective; the [Neményi stress study](https://github.com/eliottcassidy2000/math/blob/a92c9a600d11d46ad13e3d27cebbcd29db43ac86/05-knowledge/results/nemenyi_moon_blue_cuts_20261127/README.md) keeps a named cut instead of identifying it with its quotient statistic; the [elliptic point tournament orbit ledger](https://github.com/eliottcassidy2000/math/blob/a92c9a600d11d46ad13e3d27cebbcd29db43ac86/05-knowledge/results/elliptic_point_tournaments_4_10_11_20261129/README.md) warns against identifying orbit counts with actual angular order. The semicircle construction uses named order, not only the six-run count as an unlabeled configuration. No prime-side assertion is made.

```js
console.log((()=>{
function solve(n,e,stop){
const C=(1<<n)-1,Q=[];for(let a=0;a<n;a++)for(let b=1;b<n;b++){let q=0;for(let i=0;i<b;i++)q|=1<<((a+i)%n);q=Math.min(q,C^q);if(!Q.includes(q))Q.push(q);}
const P=[];for(let i=0;i<n;i+=2)for(let j=1;j<n;j+=2)P.push([i,j]); const V=Q.map(q=>P.map(([i,j])=>((q>>i)^(q>>j))&1));
const next=(a,v)=>a.map((z,i)=>Math.max(0,z-v[i]));const memo=new Map();
function can(a,d){if(!a.some(Boolean))return true;if(d<=0||Math.max(...a)>d)return false;
 const key=a.join()+':'+d;if(memo.has(key))return memo.get(key);
 let h=0;for(let i=1;i<a.length;i++)if(a[i]>a[h])h=i;
 const ans=V.some(v=>v[h]&&can(next(a,v),d-1));memo.set(key,ans);return ans;
}
const S=Array(Q.length).fill(0);let out=[];
for(let t=0;t<=stop;t++){let w=1<<t;const states=Array.from({length:w},(_,i)=>i);const H=[];let best=Infinity,first=null,examined=0,winBranch=null;
 function test(){
  let worst=0;let wmask=0;
  for(const b of states){let c=Array(n).fill(e);for(let j=0;j<t;j++){const r=b>>j&1;for(let i=0;i<n;i++)c[i]-=+((Q[H[j]]>>i&1)!==r);}
   const a=P.map(([i,j])=>(c[i]<0||c[j]<0)?0:c[i]+c[j]+1);let d=Math.max(...a);
   if(d>=best)return;
   while(!can(a,d)){d++;if(d>=best)return;}
   if(d>worst){worst=d;wmask=b;}
  }best=worst;first=H.map(i=>Q[i]);winBranch=wmask;
 }
 function f(k){if(H.length===t){examined++;test();return;}for(let i=k;i<Q.length;i++){H.push(i);f(i);H.pop();}}
 f(0);out.push([t,best,t+best,first,examined,winBranch]);
}
return {n,e,Q,out};
}
const r=[solve(6,1,4),solve(6,2,6),solve(6,3,7)];if(r.map(x=>Math.min(...x.out.map(y=>y[2]))).join()!=='5,9,12')throw Error('frontier');return r;
})());
```
