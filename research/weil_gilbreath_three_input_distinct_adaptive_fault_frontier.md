# Distinct three-input reports: exact adaptive fault frontier

The [three-input report menu](https://github.com/eliottcassidy2000/math/blob/084190e195cf8fe4f859dfee878400d6b9527ff5/research/ramanujan_mod192_third_pool_arity.md) on the mod-192 five bands has fourteen nonconstant forms modulo complement. Normalize band 4 to zero, so the masks on bands 0,…,4 are 1,…,15 except 10 (the verdict). Faults affect returned bits. Here **no form can be repeated**, and a marked erasure spends the form. In each row the values correspond to s=0,1,… from left to right.

| Wrong reports e | Adaptive verdict | Adaptive band localization |
|---|---|---|
| 0 | 2, 3, 4, 6, 7, 8, 9 | 3, 4, 5, 6, 7, 8, 9 |
| 1 | 5, 6, 8, 9, 10 | 6, 7, 8, 9, 10 |
| 2 | 8, 10, 11 | 9, 10, 11 |
| 3 | 12 | 12 |

All unlisted cases are impossible: every opposite pair differs on exactly seven allowed forms. If 2e+s+1>7, choose one complete answer word within s marked erasures and e lies of both targets, and feed those replies to any adaptive strategy. Three lies therefore cost **12 distinct adaptive**, **9 repeatable adaptive**, and **14 distinct fixed** reports for verdict. One lie with no erasures still needs five distinct reports, the same as the [distinct two-input optimum](https://github.com/eliottcassidy2000/math/blob/9944c097366f55e7eebd3cdfb399ea60b5f6d880/research/gilbreath-mod192-distinct-pooled-all-attainable-erasure-budgets.md).

## Exact recurrence

A state retains unused forms M, the five residual capacities a_i (one plus remaining lies, or zero if eliminated), and the remaining marked erasures z. A required pair of viable candidates has residual distance demand a_i+a_j+z−1. If this exceeds the entire remaining distinct-report distance or the available depth, no continuation can work, by splitting nonerased differences between the two lie allowances. If no required pair remains, stop. Otherwise try each unused form, requiring every permitted reply (both bits and, if allowed, an erasure) to lead to a winning state. Each reply spends the form. Induction on remaining depth makes the replay both an upper and a lower certificate, covering every budget below the saturation cutoff.

```js
const solve=(locate)=>{
const Q=Array.from({length:15},(_,i)=>i+1).filter(x=>x!==10),ALL=(1<<Q.length)-1;
const pairs=[];
function pc(x){let s=0;while(x){x&=x-1;s++;}return s}
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(locate||((i^j)&1))pairs.push([i,j,Q.reduce((m,x,l)=>m|(((((x>>i)^(x>>j))&1))<<l),0)]);
function best(e,s){
 let memo=new Map();
 function win(M,a,z,k){
   let ok=true;
   for(const [i,j,P] of pairs)if(a[i]&&a[j]){
     ok=false;let D=a[i]+a[j]+z-1;if(D>k||D>pc(M&P))return false;
   }
   if(ok)return true;
   if(!k)return false;
   const key=((a.reduce((acc,b)=>acc*(e+2)+b,0)*7+z)*15+k)*16384+M;
   if(memo.has(key))return memo.get(key);
   let yes=false;
   for(let l=0;l<Q.length;l++)if(M>>l&1){
     const m=Q[l],U=M^(1<<l);
     if(win(U,a.map((v,i)=>Math.max(0,v-((m>>i)&1))),z,k-1)
         &&win(U,a.map((v,i)=>Math.max(0,v-1+((m>>i)&1))),z,k-1)
         &&(!z||win(U,a,z-1,k-1))){yes=true;break;}
   }
   memo.set(key,yes);return yes;
 }
 let k=0;while(!win(ALL,Array(5).fill(e+1),s,k))k++;return k;
}
return Array.from({length:4},(_,e)=>Array.from({length:7-2*e},(_,s)=>best(e,s)));
};
const ans=[solve(false),solve(true)];
if(String(ans)!=='2,3,4,6,7,8,9,5,6,8,9,10,8,10,11,12,3,4,5,6,7,8,9,6,7,8,9,10,9,10,11,12')throw Error(ans);
```

## Why the fixed frontier saturates

Start from all 14 forms. A deleted set of h forms can charge each of the six cross-verdict pairs at most 7−D times, where D is the required distance. The three passing singleton forms each charge two pairs, every other form charges at least three. Hence deletions cost at least max(2h,3h−3) cross incidences, and h is at most 7,5,3,0 at D=4,5,6,7. The following surviving banks attain those lower bounds and also locate the band:
```
D=4: 3,5,6,9,11,12,14
D=5: 3,5,6,7,9,11,12,13,14
D=6: 2,3,5,6,7,8,9,11,12,13,14
D=7: all 14
```
This analytically certifies the high-distance end of the fixed table, independent of the subbank search. The result is about the report alphabet and not a new prime constraint.
