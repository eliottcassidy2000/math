# Exact noisy Hamming-slice budgets through nine bits and five lies

The [noisy signed/unsigned metagraph decoder](https://github.com/eliottcassidy2000/math/blob/a86b4d6441b834c6caff811e69598450eaa82e4d/research/metagraph-noisy-signed-unsigned-hamming-slice-chord-reconstruction.md) supplies lower bounds for every lie budget and matching general protocols for at most two lies. The same formulas are sharp for **every k<=9 and t=3,4,5**:
```
known weight b (0<b<k):       k−1 + t(1+max(b,k−b))
adjacent weights b,b+1:       k   + t(1+max(b+1,k−b)).
```
This is an exact finite result about extra raw-coordinate queries, with exact prior side information. It does not assert the formula for larger k or t. For example, for nine unknowns with signed weight four the worst cases are 26,32,38 extra reads with three, four and five lies, respectively. Allowing both weights four and five increases each by exactly one.

## Canonical state and fast feasibility

For each coordinate pair off one 0 reply and one 1 reply and cancel them. Such a pair uses one lie no matter what the true bit was, so subtract one from the remaining budget. The remaining readings on a coordinate have a single sign. Store their signed counts v, positive favoring true 1, plus remaining budget e. Coordinate labels are exchangeable for either slice, so sort v. If the allowed weights are invariant by complementation, reverse and negate v as a further symmetry.

Let P=sum max(v_j,0), and T_b=sum of the largest b values. The smallest mismatch cost among weight-b completions is P−T_b. Forcing coordinate j to be 1 raises that minimum by max(0,v_[k−b]−v_j), or is impossible when b=0. Forcing 0 raises it by max(0,v_j−v_[k−b−1]), or is impossible when b=k (for b=0 the increase is zero). These are order-statistic tests for whether each bit is fixed across all compatible worlds. A query on an already fixed coordinate never helps minimax depth: follow the truthful branch, which still contains all compatible worlds and costs no lie. Equal v values represent symmetric queries. For flexible coordinates, try the query and recurse on both replies, decrementing e when the answer cancels an existing opposite sign. This gives an exact upper-bound certificate by storing winning states; the prior lower bound proves optimality.

The replay tests all nontrivial cases up to complementation, with known extreme slices and zero-or-one handled by the earlier all-t theorem. The check includes 72 signed/adjacent interior cases with b>=2 (some reflected adjacent cases duplicated) and 21 cases of adjacent weights 1 and 2.

```js
function fits(k,weights,lieBudget,steps){
 const memo=new Map(), sym=weights.every(w=>weights.includes(k-w));
 function go(v,e,d){
   if(e<0)return true;
   if(sym){const r=v.slice().reverse().map(x=>-x);
     if(v.join(",")>r.join(","))v=r;}
   const key=v.join(",")+"/"+e, old=memo.get(key);
   if(old){if(d<=old[0])return false;if(d>=old[1])return true;}
   const top=[0];for(let j=k-1;j>=0;j--)top.push(top.at(-1)+v[j]);
   const pos=top[Math.max(0,v.filter(x=>x>0).length)];
   const flex=[];
   for(let j=0;j<k;j++){
     let yes=false,no=false;
     for(const w of weights){
       const base=pos-top[w];
       if(w && base+Math.max(0,v[k-w]-v[j])<=e)yes=true;
       if(w<k && base+(w?Math.max(0,v[j]-v[k-w-1]):0)<=e)no=true;
     }
     if(yes&&no&&(!j||v[j]!==v[j-1]))flex.push(j);
   }
   if(!flex.length)return true;
   if(!d)return false;
   for(const j of flex){
     const q=v[j],u=v.slice(),w=v.slice();
     u[j]++;w[j]--;u.sort((a,b)=>a-b);w.sort((a,b)=>a-b);
     if(go(u,e-(q<0),d-1)&&go(w,e-(q>0),d-1)){
       memo.set(key,[old?.[0]??-1,d]);return true;}
   }
   memo.set(key,[d,old?.[1]??Infinity]);return false;
 }
 return go(Array(k).fill(0),lieBudget,steps);
}
let checked=0;
for(let k=3;k<=9;k++)for(let t=3;t<=5;t++){
 if(!fits(k,[1,2],t,k+t*(1+Math.max(2,k-1))))throw Error([k,t]);
 checked++;
}
for(let k=4;k<=9;k++)for(let b=2;b<=Math.floor(k/2);b++)
 for(let t=3;t<=5;t++)for(const w of [[b],[b,b+1]]){
   const m=w.length===1?k-1+t*(1+Math.max(b,k-b)):k+t*(1+Math.max(b+1,k-b));
   if(!fits(k,w,t,m))throw Error([k,w,t,m]);
   checked++;
 }
console.log({checked});
```
