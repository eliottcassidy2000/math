# Exact hot horizon in the paired dyadic run-cap model

Extend the [dyadic fold test](https://github.com/eliottcassidy2000/abstract-structures/blob/6d7e218cd310d86748382b388ca352ea368261c1/abstract-concepts/gilbreath-many-short-dyadic-persistence-pairing-and-run-cap.md) from the no-pair regime to every fixed number m≥1 of pairs. As there, the word goes through position D+R, D dyadic, 0≤R<D, contains k equal short gaps including position 0, and all long runs have length at most w−1. The apex is hot from depths D through D+R. This is exactly a run-cap statement, not sufficiency at the prime wheels.

Set v=k−1−2m (the number of unpaired middle shorts), W=w−1 if v>0 and W=w otherwise. Define
```
 δ0 = max(m−1, D−(v+1)w)
 δ1 = (m−1)w
 R* = min(D−v−1, δ1+W+w−1).
```
If v<0, W<1, δ0>δ1, or R*<δ0+1, no word with exactly m pairs persists. In every other case the **entire feasible interval** is δ0+1≤R≤R*. The largest horizon with arbitrary pairing is the maximum over these choices and the known no-pair formula.

In particular for k=4,w=D/2, one pair gives exactly R*=D−2; for k=5,w=D/2 with two pairs, R*=D−1. The latter really attains the full block: for D≥4 choose early shorts 1 and w+1 and their mates, in addition to position 0, stopping at 2D−1. This includes D=4, where w+1=D−1. It neither predicts a prime occurrence nor checks wheel admissibility.

## Receipt

The fold test puts the m paired short positions at x_1<⋯<x_m in [1,R] and at D+x_1,…,D+x_m, plus v middle shorts in (R,D). There is no short at D. Let δ=x_m−x_1. Consecutive short positions may differ by at most w, and after the last short there may be at most w−1 further cells.

Within a wing, δ can be any integer of [m−1,(m−1)w], by splitting it into m−1 increments of size 1,…,w. The central bridge has length D−δ and requires at most (v+1)w. It can contain v middle shorts only if v≤D−R−1. If v>0, the last middle short is at most D−1 and must reach D+x_1, which forces x_1≤w−1; for v=0 the initial run simply requires x_1≤w. The first middle short, if any, must be at least R+1, so x_m≥R−w+1, already the requirement from the terminal run. The exact bounds on the wing origin are therefore
```
 max(1,R−w+1−δ) ≤ x_1 ≤ min(W,R−δ).
```
Together the conditions give
`max(δ0,R−W−w+1) ≤ δ ≤ min(δ1,R−1)`,
equivalent to the displayed feasibility interval when W,w≥1 and R≤D−v−1.

For sufficiency choose such δ and x_1. Fill the wings by bounded increments. If v>0 choose the middle positions
`y_i=min(x_m+iw,D−v+i−1)`, i=1,…,v.
Then y_1≥R+1, y_v≤D−1, the increments are positive and at most w, and y_v≥D+x_1−w by the two central inequalities x_m+vw≥D+x_1−w and x_1≤w−1. If v=0 the two wings join directly by D−δ≤w. Thus the certificate gives actual positions, not just a total-gap inequality.

## Replay

```js
function horizon(D,k,w,m){
 const v=k-1-2*m;if(m<1||v<0||w<1)return -1;
 const W=w-(v>0?1:0);if(W<1)return -1;
 const delta=Math.max(m-1,D-(v+1)*w),top=(m-1)*w;
 const R=Math.min(D-v-1,top+W+w-1);
 return delta<=top&&R>=delta+1?R:-1;
}
let c=0;
for(const D of [4,8,16])for(let k=3;k<=5;k++){
const brute=new Map();
for(let R=0;R<D;R++){const T=D+R;
 function visit(S,t){
 if(S.length===k){
 const U=new Set(S);
 if(U.has(D)||Array.from({length:R},(_,i)=>i+1).some(j=>U.has(j)!==U.has(D+j)))return;
 const m=S.filter(x=>x>D).length;if(!m)return;
 const wmin=Math.max(...S.slice(1).map((x,i)=>x-S[i]),T-S.at(-1)+1);
 for(let w=wmin;w<=D+2;w++)brute.set([w,m].join(),R);
 return;
 }
 for(let j=t;j<=T;j++)visit([...S,j],j+1);
 }
 visit([0],1);
}
for(let w=1;w<=D+2;w++)for(let m=1;m<=(k-1)/2;m++){
 if(horizon(D,k,w,m)!==(brute.get([w,m].join())??-1))throw Error(String([D,k,w,m]));
 c++;
}
}
if(c!==136)throw Error(String(c));
```

The distinction matches the odd-clock phase work: a delayed mark can migrate to the paired wing without changing the observed prefix, but the placement is still subject to the seam and end capacities. A prime q not dividing B supplies w=q−1 as a necessary bound; this replaces the one-pair threshold with exact horizons for every m at that run-cap relaxation.
