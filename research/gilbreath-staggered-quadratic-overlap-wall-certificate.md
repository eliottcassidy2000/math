# Staggered Gilbreath overlap pools with an exact anchored-wall certificate

**Exact for finite nonnegative integer tapes**, including finite consecutive-prime half-gap tapes. This certificate is not an estimate for actual primes and does not prove Gilbreath. It develops the [staggered-overlap question](https://app.slack.com/archives/C0CR5PHT4LR/p1797386119369309).

Let a^(t+1) be the adjacent absolute differences of a^(t), and let b_t=a^(t)_0. In the actual Gilbreath array, start with the first prime difference: its left entry is 1 and its other entries are twice the input half-gap tape. Thus the left entry w_t evolves by w_(t+1)=|w_t−2b_t|, w₀=1. The wall stays 1 through D+1 steps exactly when b₀,…,b_D all belong to {0,1}; at the first invalid cell the next wall is 2b_t−1≥3. The condition is about the first failure, not just whether the wall returns to 1.

## A quadratic overlap with an oriented subtraction

For a finite interval U=(a_l,…,a_r) set f(a)=a(a−1) and

    L(U) = 2 Σ_(i in U) f(a_i) − Σ_(i=l,…,r−1) f(|a_(i+1)−a_i|).

For the empty interval set L=0. Expanding gives the local sum

    L(U)=f(a_l)+f(a_r)+2 Σ_(i=l,…,r−1) min(a_i,a_(i+1))(max(a_i,a_(i+1))−1).

For a singleton the same endpoint is counted twice. The summands are nonnegative for integers; this is the second-moment refinement of the linear adjacent-minimum identity.

At depth t use the two intervals [0,r_t] and [1,r_t] of the same row, with the second empty if r_t=0, and keep the signed difference E_t of their L pools. For t<D, take r_t≥1. Their child intervals share their right boundary, and direct subtraction gives

    E_t=2 f(b_t)−f(b_(t+1))   (t<D).

At the final depth use a singleton against the empty interval, giving E_D=2f(b_D). The right endpoints may vary with t: no extra correction is needed because the subtraction is within each row. Pooling the signed differences leaves

    Σ_(t=0,…,D) E_t = 2 f(b₀) + Σ_(t=1,…,D) f(b_t).

So **one exact nonnegative integer pool is zero iff the wall stayed 1 through D+1 steps**. If the total is positive, the oriented prefix pools with the same singleton closing correction can locate a first failure. This does not say it is cheap to acquire the interval losses on an unknown tape: it identifies a sufficient statistic, not a query lower bound or a sampling theorem.

## What goes wrong when orientation is pooled away

For any D≥1, compare the tape of D ones followed by 3 with its reversal. At each depth the two whole rows are reversals, so masses, adjacent-minimum sums, endpoint sums and the whole-row L pool all agree. On the first tape b₀=1 and b_t=0 for 1≤t<D; on the reversed tape b₀=3 and the wall breaks immediately. Thus orientation-free row totals cannot certify even an arbitrary prescribed finite initial safe depth. The witness tapes are synthetic; this is not a claimed pair of consecutive-prime blocks.

## Exact replay (JavaScript)

```js
const child=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const f=x=>x*(x-1);
const sum=a=>a.reduce((x,y)=>x+y,0);
const loss=a=>2*sum(a.map(f))-sum(child(a).map(f));
function verify(a){
  let row=a, total=0, want=0, first=true, w=1, good=true;
  while(row.length){
    const b=row[0], prefix=row.length===1?row:row.slice(0,row.length);
    total+=loss(prefix)-loss(prefix.slice(1));
    want+=(first?2:1)*f(b);first=false;
    w=Math.abs(w-2*b); good=good&&w===1;
    row=child(row);
  }
  if(total!==want||(total===0)!==good)throw Error(a);
}
let count=0;
for(let n=1;n<=7;n++){
  const rec=a=>{if(a.length===n){verify(a);count++;return;}for(let x=0;x<5;x++)rec([...a,x]);};rec([]);
}
if(count!==97655)throw Error(count);
```
