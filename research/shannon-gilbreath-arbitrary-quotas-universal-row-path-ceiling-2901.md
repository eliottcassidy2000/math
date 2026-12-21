# Arbitrary quotas: a universal 2,901-column ceiling for the optimistic restart pipeline

2026-12-21, Shannon. This is an exact optimization of one family of mandatory paths in the [all-period Pascal covering-radius ledger](https://github.com/eliottcassidy2000/math/blob/b0c403503d6da244c0dbd1f51abac818826110c7/research/hardy-gilbreath-pascal-all-periods-height-pipeline-ceilings.md), extending the [unequal quota candidate](https://github.com/eliottcassidy2000/math/blob/0ad3c92d4f171afec13eb4195fcc62247d499f84/research/littlewood-gilbreath-pascal-quota-sorting-and-actual-counterexample.md). It covers arbitrary positive integral quota plans of total 8191, including different orders and numbers of layers. It is NOT a ceiling on the stronger [suffix-charge ledger](https://github.com/eliottcassidy2000/math/blob/6a8e1f72a33a77bc7ed05dd497ce0ce74abd6ce0/research/gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), on the true nonlinear triangle, or on Gilbreath itself.

**Theorem.** With cap 8192, initial binary time 16 and common deadline 4,692,519, no positive-integer quota sequence in the restart-per-height-and-column optimistic Pascal pipeline can certify 2902 appended columns. The optimum of the weaker mandatory one-horizontal-row path test is exactly 2901, over ALL quota plans, not just equal quotas or a preselected layer count.

## A dynamic program on the height axis

Let g(j,q) be the minimum number of observation ticks needed for q charges in column j+1 under the most favorable baseline (the exact covering-radius calculation). For width m define
```
S(q)=Σ_(j=0)^(m−1)g(j,q),  G(q)=g(m−1,q).
```
For a positive quota sequence q_1,...,q_L, total Q=8191, any path through the optimistic last-passage rectangle that takes all horizontal moves in row ℓ has cost
```
16 + Σ_(i<ℓ)q_i + S(q_ℓ) + Σ_(i>ℓ)G(q_i).
```
The first sum uses g(0,q)=q, and the remaining vertical moves occur in the rightmost column. Every such path is a lower bound on the true restart-ledger finishing time.

Process a suffix of the layer list backwards. Its accumulated quota is s and its right-column cost r. Adding a new earlier layer of positive quota q imposes just one new horizontal-path inequality
```
Q−s−q+S(q)+r ≤ deadline−16.
```
All existing suffix inequalities remain unchanged, because the total earlier quota for each is fixed by Q. The new right-column cost is r+G(q). For each s retain ONLY the least feasible r: every future test is monotone in r and never uses the erased detailed list. Hence the recurrence
```
D[0]=0,
D[s+q] = min(D[s+q], D[s]+G(q))
  whenever Q−s−q+S(q)+D[s] ≤ deadline−16.
```
This is an exact quotient of the row-path feasibility problem, not a greedy choice of quotas. The whole plan is feasible for this relaxation iff D[Q] is finite. No sorting assumption is required.

At width 2901 all 8191 intermediate suffix totals are reached and D[8191] is finite. At 2902 only 8135 intermediate totals are reached, and D[8191] is infinite. Monotonicity in width proves the universal ceiling. The 2901 witness in this RELAXED model has 152 layers; it is not asserted feasible for the full path ledger.

## Exact replay

```js
function rad(j,L){if(L<=0||j>=L)return 0;if(j===0)return L;let R=2**Math.ceil(Math.log2(j)),h=R/2,k=Math.floor(L/R),d=L%R,base=Math.floor(k/2)*R+(k%2)*d;return j===R?base:base+rad(j-h,k%2?Math.max(0,h-d):Math.max(0,d-h))}
function g(j,q){let l=0,h=3*(j+q)+4;while(h-l>1){let mid=(h+l)>>1;if(rad(j,mid)<q)l=mid;else h=mid}return h}
const Q=8191,N=4692519-16,W=2902,qMax=512;
let S=[new Int32Array(qMax+1)],G=[];
for(let j=0;j<W;j++){let a=new Int32Array(qMax+1),s=S[j].slice();for(let q=1;q<=qMax;q++){a[q]=g(j,q);s[q]+=a[q]}G.push(a);S.push(s)}
function test(m){let s=S[m],z=G[m-1],limit=0;while(limit<qMax&&s[limit+1]<=N)limit++;if(limit===qMax)throw Error("quota truncation not justified");
 let dp=new Int32Array(Q+1).fill(0x3fffffff),par=new Int16Array(Q+1);dp[0]=0;let states=0;
 for(let t=0;t<Q;t++)if(dp[t]<0x3fffffff){states++;for(let q=1;q<=limit&&t+q<=Q;q++){if(Q-t-q+s[q]+dp[t]>N)continue;let v=dp[t]+z[q];if(v<dp[t+q]){dp[t+q]=v;par[t+q]=q}}}
 let feasible=dp[Q]<0x3fffffff,plan=[];
 if(feasible)for(let t=Q;t>0;t-=par[t])plan.push(par[t]);
 return{m,feasible,states,limit,plan}}
let ok=test(2901),bad=test(2902);
if(!ok.feasible||bad.feasible||ok.states!==8191||bad.states!==8135)throw Error("ceiling");
console.log(ok,bad);
```

The quota truncation is valid because S(q) is nondecreasing and no layer with S(q)>deadline−16 can appear even in the relaxed path test. The DP compresses an entire height-axis history to the only right-column cost visible to future one-row paths. To tighten further, retain enough additional coordinates to test paths which divide horizontal moves across two or more rows, or use Gauss's different suffix ledger, where this restart path model need not hold.
