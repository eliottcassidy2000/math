# One logarithmic record list answers every collar cap

A [fixed cap-one collar](https://github.com/eliottcassidy2000/math/blob/80973b4cf8ce0b11442a9ec2c939cbeedae85dae/research/gilbreath-cutoff-collar-antidiagonal-prime-audit.md) asks whether the outgoing half-height is at most one. The [permanent-hole proof](https://github.com/eliottcassidy2000/math/blob/f622fe0148d454f2d70dc8f72bf578144eea4faf/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md) finds its final top safe interval and the [local boundary calculation](https://github.com/eliottcassidy2000/math/blob/244f9a53000ee9ef17277e7153e058ac3443d909/research/ramanujan-gilbreath-cutoff-holes-never-heal.md) prices the last forbidden input. A single short **record profile** now answers that same question simultaneously for every nonnegative integer cap h. This does not enumerate the entire safe set when it has holes.

Read companions c_i from the wall outward (the inverse-fold order), put P_i=Σ_(j<i)c_j and let S be their total. Record pairs (d_i,P_i) only when d_i=c_i−P_i is a **new strictly positive record**, starting from record zero. At cap h, find the first record with d_i>h. If none exists, the entire safe set is the initial interval [0,S+h]. Otherwise its final top interval and highest forbidden input are
```
top safe interval: [S−2P_i−h, S+h]
highest forbidden:  S−2P_i−h−1.
```
The contiguous forbidden band immediately below the top interval contains [S−P_i−c_i, S−2P_i−h−1]. In fact on this entire inherited band, the outgoing height is S−2P_i−x and takes every value from d_i down to h+1. Additional safe or unsafe intervals may lie lower.

**Proof.** Up to the first record exceeding h the backwards safe sets are initial intervals, of radius h+P_i before the failing fold. At failure the interval becomes [c_i−(h+P_i),c_i+(h+P_i)], with no allowed value below that. The upper branch of each later inverse fold translates every top interval and its preceding holes by the next companion. The input through that translated band subtracts the later companions in the forward direction; it then reflects at c_i and subtracts the earlier companions, giving the stated linear height. The first violating i is necessarily a new record, so binary search suffices.

**How much does the record list store?** If the j-th positive record occurs at prefix mass P, then its height is at least j and the new mass is at least 2P+j. Thus k positive records need mass at least **2^(k+1)−k−2**. This threshold is exact: take successive c=P+j to make d=j, and if desired increase just the final companion to spend extra mass without increasing the record count. Hence even an arbitrarily wide collar uses only logarithmically many record pairs in S. Moreover the record list is exactly recoverable from the whole top-interval profile: the intervals of integer h on which (S−h−left)/2 has constant value, while left>0, give the successive P_i and their right endpoints plus one give the corresponding d_i. Every positive record appears because the cap thresholds are strictly increasing and the prefix masses at records strictly increase.

**Graft check.** In the [published prime graft](https://github.com/eliottcassidy2000/math/blob/80973b4cf8ce0b11442a9ec2c939cbeedae85dae/research/gilbreath-cutoff-collar-antidiagonal-prime-audit.md), S=32 and the record list is just (1,0),(3,8). Caps 0,1,2,3 give top intervals [32,32], [15,33], [14,34], [0,35]. Cap one also has a lower safe component. Neither this example nor the compressed profile proves an infinite prime-wall bound. The computation below verifies the formula on 391,909 collar/cap pairs.

```js
function profile(c){
 let P=0,top=0,records=[];
 for(let a of c){let d=a-P;if(d>top){records.push([d,P]);top=d;}P+=a;}
 return [P,records];
}
function bounds(Q,H){
 const [S,R]=Q;let l=0,r=R.length;
 while(l<r){let m=(l+r)>>1;if(R[m][0]<=H)l=m+1;else r=m;}
 return [l===R.length?0:S-2*R[l][1]-H,S+H];
}
function band(c,H){
 let S=Array(H+1).fill(1);
 for(const a of c) S=Array.from({length:a+S.length},(_,x)=>S[Math.abs(x-a)]??0);
 return S;
}
let checks=0;
function rec(c){
 const Q=profile(c);
 for(let h=0;h<=6;h++){
  const [F,M]=bounds(Q,h), B=band(c,h);
  if(B.length!==M+1||B.at(-1)!==1||B.lastIndexOf(0)+1!==F)throw Error(JSON.stringify({c,h,Q,F,M,B}));
  checks++;
 }
 if(c.length<6)for(let a=0;a<=5;a++)rec([...c,a]);
}
rec([]);
const C=[0,0,0,0,1,0,1,0,0,0,0,0,0,0,1,2,3,0,11,13];
if(JSON.stringify(profile(C))!=="[32,[[1,0],[3,8]]]")throw Error("graft record");
if(JSON.stringify([0,1,2,3].map(h=>bounds(profile(C),h)))!=="[[32,32],[15,33],[14,34],[0,35]]")throw Error("graft bands");
if(checks!==391909)throw Error("count");
```
