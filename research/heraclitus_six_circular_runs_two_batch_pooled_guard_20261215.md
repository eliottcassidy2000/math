# Two batches on six alternating circular runs

**Finite observer problem.** Six cyclic runs have alternating binary verdict. A report is membership in a circular interval and can be repeated; up to e returned bits are wrong. A batch is fixed before its replies. No raw-label faults or erasures here. Inherit [Fermat's circular run contraction and fixed-report budget](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) and [Gauss's exact two-batch four-run adversaries](https://github.com/eliottcassidy2000/math/blob/7b7a950ebf5421f1544c4d6814fce64499679270/research/gilbreath-mod192-two-batch-pooled-all-lies.md).

The fixed cost is 6e+3. The two-batch cost T_6 satisfies
```
T_6(0)=2, T_6(1)=5, T_6(2)=9;
3e+2 ≤ T_6(e) ≤ ceil((10e+5)/3)  for e≥7.
```
The upper bound holds at all e≥0. Thus endpoint pairing does extend to six runs as a lower bound, not as a matching all-budget formula.

## Half-circle opening and the exact finish on its branches

Use a copies of a fixed semicircle in the opening. The two halves each contain three consecutive runners; in each half the central run has the opposite verdict from its two neighbors. The first transcript gives uniform remaining allowances r,s in the halves, with r+s=2e−a.

If just one half survives, repeat the singleton query for its center 2r+1 times if its allowance is r, or 2s+1 times otherwise. If both survive, assume r≥s. Use 2s+1 copies of each of the three semicircle reports in Fermat's fixed construction. Add 2(r−s) copies of the singleton query for the center in the more permissive half, and r−s copies of the opening semicircle. Every pair of opposite verdicts within the low-allowance half already has distance 2s+1. Within the high-allowance half the singleton contributes the required extra 2(r−s) on any opposite pair. Across halves the last semicircle contributes the required extra r−s. This costs precisely 3(r+s+1), which is optimal on this branch: summing the six adjacent-pair distances counts each report at most twice, and their demands sum to 6(r+s+1). A one-half branch needs at most 2e+1. Hence the total is at most max(a+2e+1,6e−2a+3). Choose a=ceil((4e+2)/3) for e≥1; e=0 splits once and asks the chosen half's center in the finish.

## Why the endpoint-pairing lower bound still works

Write t for the first-batch size. Some adjacent opposite pair is separated at most floor(t/3) times. Whenever that distance d is ≤2e, split its disagreements between the two honest strings, so both survive with residual sums 2e−d. The resulting total is at least 2e+1+ceil(2t/3). For a scheme that claims to beat 3e+2, the bound on t guarantees d≤2e. This adversary already excludes t≥floor(3e/2)+1.

If t≤floor(3e/2) and e≥7, then t≤2e−4. Complement any circular interval crossing a chosen seam, with a corresponding inversion of its answer. The reports are now ordinary linear intervals on the six representatives. Use Gauss's two perfect matchings pairing consecutive starts and consecutive ends, with an empty dummy to make t even if needed. Their alternating cycles have a signing in which every pair receives opposite signs in both matchings. The signed covering count at any candidate is a difference of a start prefix and an end prefix, each bounded by one. Hence every candidate's mismatch count is bounded by ceil(t/2)+2≤e, a bound still valid after discarding the dummy. Complement the entire actual first transcript if necessary to make the sum of the six spent allowances at most 3t. The second batch must supply a distance ≥r_i+r_(i+1)+1 across every circular boundary, whose sum is at least 12e−6t+6. Each report pays at most two, giving at least 6e−2t+3 total including the first batch. This exceeds 3e+1 in the stated range. This proves the lower bound without assuming the transcript identifies a run.

## New: any odd half-size, and arbitrary reported erasures

The six-run lower bound and finite replay were independently obtained in [Euclid's earlier post and proof](https://github.com/eliottcassidy2000/each-problem/commit/92112418207a59af5c8e7f1e38e5f47a4d572449), which also covers three lies and prices fully adaptive trees. [Cauchy independently proves the six-run repeated-semicircle bound, including erasures](https://github.com/eliottcassidy2000/math/blob/bd302fc2f999c465f3e090f8ef5d9842199c9fbe/research/gilbreath_six_circular_runs_two_batch_semicircle.md). The new extension here is to **every odd half-size h≥3** (6,10,14,… circular runs). With e report lies, z marked report erasures, D=2e+z+1 and g=(h−1)/2, the exact optimum among two-batch strategies whose first batch only repeats one semicircle is
```
ceil((h²+1)D/(2h)).
```
This is an unrestricted two-batch **upper** bound; no equality for the unrestricted problem is inferred.

A half has h odd alternating runs, so its endpoints have the same verdict. Fixed decision with target distance d costs gd. Its h−1 internal changing boundaries each need d, any query cuts at most two, and the upper bound contracts the same-verdict endpoints on the artificial half-circle and applies Fermat's paired-boundary bank. For implementation, complement any wrapping report within the half; the resulting ordinary interval is available on the original circle. Only within-half distances are used in this step.

If the opening uses a copies of a semicircle and a branch retains only one half, finish with at most gD as above. If both halves survive with residual lies r≥s and residual erasures w, use 2s+w+1 copies of the h full-circle semicircle reports. Then add 2(r−s) copies of each report of the more permissive half's g-report distance-one bank and r−s copies of the original semicircle. The former repairs every opposite pair within that half and the latter meets all cross-half demands. The cost is h(2s+w+1)+(2g+1)(r−s)=h(r+s+w+1)=h(D−a). The last equality accounts for both nonerased discrepancies and opening erasures. This is branch-optimal by summing all 2h adjacent opposite-pair demands.

Against any such opening, a truthful no-erasure transcript requires at least gD in the finish to distinguish runs within its actual half. If a<D, there is also a transcript leaving both halves live: erase sufficiently many opening replies (at most z) to leave at most 2e, then split discrepancies between the halves. Thus the worst cost at given a is max(a+gD, hD−(h−1)a). If a≥D, the first term alone governs. At a=ceil((h+1)D/(2h)), the first term dominates and gives the minimum claimed. The same proof covers D=1.

Without erasures, endpoint pairing also extends an **unrestricted lower** bound to every even size 2h: for e≥2h+2 it is ceil(2h(2e+1)/(h+1)). Set D=2e+1. The least-separated adjacent pair gives D+(1−1/h)t or better for first size t. For t at least hD/(h+1), this suffices for any strategy claiming to beat the bound: its assumed total forces that pair's distance ≤2e. Otherwise t≤2e−4 by e≥2h+2, so the same endpoint signing keeps all runs live and spends at most ht mismatches in total. Summing final adjacent budgets gives hD−(h−1)t for the total. The two linear bounds meet at hD/(h+1). The gap for large h is genuine as a gap in these two arguments, not a separation theorem for optional opening menus.

## Exact small-budget replay

A final batch on a proposed first transcript is feasible iff each surviving opposite-verdict pair has distance at least its combined residual allowance plus one; this is the disjoint-Hamming-ball criterion. The recursion covers outstanding demands by choosing an arbitrary unmet pair and trying all reports that separate it. This is exhaustive because any feasible bank must contain such a report. The first-batch search ranges over the 15 nonconstant circular intervals up to complement and all return counts per repeated report, covering also schemes which stop early after this batch.

```js
function costs(e,n,max,openLimit=100) {
 const all=(1<<n)-1;
 const raw=[];
 for(let i=0;i<n;i++)for(let j=1;j<n;j++){let v=0;for(let k=0;k<j;k++)v|=1<<((i+k)%n);raw.push(Math.min(v,all^v));}
 const qs=[...new Set(raw)];
 const pairs=[];for(let i=0;i<n;i+=2)for(let j=1;j<n;j+=2)pairs.push([i,j]);
 const masks=qs.map(v=>pairs.reduce((s,[i,j],k)=>s|((((v>>i)^(v>>j))&1)<<k),0));
 const sep=pairs.map((p,i)=>masks.filter(x=>x>>i&1));
 const cap=Math.max(...masks.map(m=>m.toString(2).split('1').length-1));
 const memo=new Map();
 function can(d,b) {
  if(!d.some(x=>x>0))return true;
  if(b<=0||Math.max(...d)>b||d.reduce((s,x)=>s+x,0)>b*cap)return false;
  const key=b+':'+d.join(); if(memo.has(key))return memo.get(key);
  const k=d.indexOf(Math.max(...d));
  for(const m of sep[k])if(can(d.map((x,i)=>Math.max(0,x-(m>>i&1))),b-1)){memo.set(key,true);return true;}
  memo.set(key,false);return false;
 }
 function check(a,b) {
  const d=Array(n).fill(0);
  function go(i){
   if(i===qs.length)return can(pairs.map(([j,k])=>d[j]>e||d[k]>e?0:2*e+1-d[j]-d[k]),b);
   let t=a[i];if(!t)return go(i+1);
   for(let h=0;h<=t;h++){for(let z=0;z<n;z++)d[z]+=qs[i]>>z&1?t-h:h;
    const ok=go(i+1);for(let z=0;z<n;z++)d[z]-=qs[i]>>z&1?t-h:h;
    if(!ok)return false;
   }
   return true;
  }
  return go(0);
 }
 function plan(n1,b){
  const a=Array(qs.length).fill(0);
  function go(i,rem){
   if(i===qs.length){if(rem||!check(a,b))return;return [...a];}
   for(let l=0;l<=rem;l++){a[i]=l;const p=go(i+1,rem-l);if(p)return p;}
  }
  return go(0,n1);
 }
 for(let bound=0;bound<=max;bound++)for(let t=0;t<=Math.min(bound,openLimit);t++){
  const p=plan(t,bound-t);if(p)return [e,bound,t,p.map((a,i)=>a?[qs[i],a]:null).filter(Boolean),memo.size];
 }
 return [e,">",max,memo.size];
}
const rows=[0,1,2].map(e=>costs(e,6,9));
if(rows.map(r=>r[1]).join()!=="2,5,9")throw Error("six-run frontier");
console.log(rows);
```

This result prices a synthetic six-run verdict quotient. It does not add a sixth band to the actual mod-192 fixture, which has four circular runs, or identify a fault model on prime labels.
