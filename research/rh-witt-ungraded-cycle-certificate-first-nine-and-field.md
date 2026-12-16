# Ungraded Witt path matrices: the field case and the first nine corner-marked taps

Compare [Lagrange's ungraded counterexample](https://github.com/eliottcassidy2000/math/blob/02bc5384f2e1a24cbc192adc0f0b4b148709f8c1/research/rh-witt-ungraded-cycle-test-two-resource-boundary.md) with the [graded shortest-cycle algorithm](https://github.com/eliottcassidy2000/math/blob/e0dd77590da5c63ab99aaf39fef027b56a6face9/research/rh-witt-shortest-surviving-cycle-exact-principal-minor-test.md). A nonzero surviving cycle means its product in the truncated coefficient ring is not zero.

## Arbitrarily many taps over a field, no common height

Over F[T]/(T^(D+1)), arbitrary polynomial entries are allowed. Give each nonzero entry weight its least T-exponent. A cycle survives exactly when its total weight is ≤D. Choose a surviving simple cycle of least vertex count r. In the principal minor on those r vertices, only the diagonal and Hamilton cycles can survive. If two different Hamilton cycles survived, their combined directed multigraph has total weight ≤2D. A noncommon edge, followed by the first cycle's return path, gives a proper shorter cycle. Remove it and decompose the Eulerian remainder into simple cycles. There are at least three cycles overall, at most one of length r, since the total length is 2r and the first removed cycle has length <r. At least two are proper and so have total weight at least 2(D+1), a contradiction. Therefore exactly one nontrivial term survives in that minor. This gives an exact minimum-degree cycle test, with no grading or leading-sign assumption.

## Two cutoffs at once, through order nine

Over (Z/p^k)[T]/(T^(D+1)), assume each nonzero off-diagonal entry is p^a T^b times a unit, meaning the least T-exponent of the entry already realizes its least p-adic valuation. The surviving-cycle test is exact for any matrix of order ≤9, for all p, k and D simultaneously. More generally it detects the obstruction in a larger matrix when the shortest surviving cycle has length at most 9.

Reason: for each r≤9, a pair of distinct directed Hamilton cycles on the same r vertices decomposes as a directed arc **multiset** into proper simple cycles, each shorter than r. This finite purely combinatorial statement is exhaustively certified below. There are at least three proper cycles by total edge count. If both Hamilton cycles survived, the sum of their a-weights would be ≤2(k−1), and the sum of their b-weights would be ≤2D. By minimality of r, every proper cycle fails at least one of the two cutoffs: valuation ≥k or exponent ≥D+1. Among three such cycles two must fail the same cutoff, a contradiction in that resource. Thus only one Hamilton term survives in the minor, and cancellation is impossible.

The replay handles common edges as two copies, lists every proper simple directed cycle once by its least vertex, and reduces the multiset one cycle at a time, fixing the first residual arc with the fewest candidate cycles. The first Hamilton cycle can always be relabeled to (0,1,...,r−1), so the checked cases are exactly (r−1)!−1 for each r. The totals are 1, 5, 23, 119, 719, 5,039, 40,319; all 46,225 admit the decomposition. This does not prove the all-size two-resource statement; the unrestricted polynomial-ring counterexample already survives on three taps when the least exponent and least valuation occur in different coefficients.

```js
function cycleAudit(n){
const v=Array.from({length:n},(_,i)=>i);
function* perms(a){if(!a.length){yield [];return;}for(const i of a)for(const p of perms(a.filter(j=>j!==i)))yield [i,...p];}
const first=v.map(i=>(i+1)%n);let count=0,bad=[];
for(const t of perms(v.slice(1))){const seq=[0,...t];const second=Array(n);seq.forEach((i,j)=>second[i]=seq[(j+1)%n]);if(first.every((x,i)=>x===second[i]))continue;count++;
const adj=first.map((j,i)=>j===second[i]?[j]:[j,second[i]]);
const cap=new Int8Array(n*n);for(const i of v){cap[i*n+first[i]]++;cap[i*n+second[i]]++;}
const by=Array.from({length:n*n},()=>[]);
function dfs(s,x,mask,path){for(const j of adj[x]){
 if(j===s&&path.length>=1&&path.length+1<n){const c=path.concat(x*n+j);for(const e of c)by[e].push(c);}
 if(j>s&&!(mask>>j&1)&&path.length+2<n)dfs(s,j,mask|1<<j,path.concat(x*n+j));
}}
for(const s of v)dfs(s,s,1<<s,[]);
function cover(left){if(!left)return true;let opts=null;for(let a=0;a<cap.length;a++)if(cap[a]){
 const now=by[a].filter(c=>c.every(z=>cap[z]));if(!now.length)return false;
 if(!opts||now.length<opts.length)opts=now;if(opts.length===1)break;
}
for(const c of opts){for(const a of c)cap[a]--;if(cover(left-c.length))return true;for(const a of c)cap[a]++;}return false;}
if(!cover(2*n))bad.push(seq);
}
return {n,count,bad};}
for(let r=3;r<=9;r++){
  const row=cycleAudit(r);
  if(row.bad.length)throw Error(JSON.stringify(row));
  console.log(r,row.count);
}
```
