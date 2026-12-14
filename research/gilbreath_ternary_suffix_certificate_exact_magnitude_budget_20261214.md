# Which exact magnitudes are compulsory in a ternary right-edge certificate?

[Gauss's sparse scan](https://github.com/eliottcassidy2000/math/blob/05a103cc2d0e66914e856a845046bf63a6c59682/research/gilbreath_terminal_gap_exact_signed_tail_deficit_20261214.md) supplies the three colors zero, positive odd and positive even, with a common historical bound M for each half-driver. It used at most 34 exact magnitudes per prime prefix in a finite census. That count is **pointwise optimal** for its robust suffix-and-gap certificate, even if we permit reads in any order. Any extra certification expense at a gap record is an exact largest-gain rule.

## The certificate being priced

For each half-driver, let [l_i,u_i] be the extreme values consistent with its color and M. Reading one exact magnitude sets both endpoints to the true a_i. We require both conditions against every independent completion: no driver exceeds one plus its suffix mass, and the total mass plus one reaches the requested half-gap B. Equivalently, in a backwards scan with K initially 1, require u_i<=K, then update K+=l_i; the final K must be at least B. This equivalence uses disjoint positions: a failing inequality can attain its own upper endpoint and every later lower endpoint simultaneously. This prices the *robust sufficient certificate*, not every possible way to prove the wall apex on an actual prime board.

## Ordered certificate optimum without ordered queries

All nonzero color upper endpoints are M or M−1, and all their lower endpoints are at least one. Until the budget reaches M, greedy only reads a positive position when its upper endpoint is above the budget. The first positive position that greedy can leave unread has u_i>=M−1, so even taking only l_i immediately reaches budget at least M. No later position can then require a read.

Before that first optional positive position, every rightward positive magnitude where greedy calls for a read is compulsory in **every** certificate: induct from the end. All previously encountered positives are already compulsory and all zeros are known, so no extra rightward reading could pay for the next driver. If the exact read fails the inequality, even the true driver vector fails at that position. Otherwise the resulting compulsory set certifies the whole suffix condition. For B<=M (a nonrecord half-gap), any optional positive reaches the entire cap; if none is optional, all relevant heights are already exact and the remaining budget is known.

For a larger B, keep the compulsory set and consider the baseline final budget. An optional reading adds exactly a_i−l_i; it cannot invalidate any inequality. Hence the minimum extra number is the shortest list of the largest such gains whose sum fills the remaining shortfall, or no certificate if even the whole gain list is insufficient. This is a pointwise record-certificate formula; it is **not** an adaptive algorithm for discovering unseen gains. On a supplied board where the original backwards scan already meets B, its read count is the exact minimum. Thus the observed maximum of 34 in Gauss's successful finite census is not an artifact of the scan order.

Sharp worst case: for odd M>1, M−1 positive odd drivers all actually equal to one are all compulsory; their budget begins at one and only reaches the shared upper endpoint at the end. With parity alone and even upper bound at least two, an arbitrarily long string of actual zeros can instead force one read at every position. This explains why the zero color changes the worst-case query bound.

Atlas routes: [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) asks which costs earlier information can actually pay; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) separates a certified zero from an even read; and [local updates versus global reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read) tests necessity of a location rather than the time it was read. Neither optimality nor a finite successful scan proves the actual infinite wall.

## Exhaustive check for small boards
```js
function certificate(a,M,B){
 const lo=a.map(x=>x===0?0:(x&1)||2),hi=a.map(x=>x===0?0:M-((M-x)&1));
 let K=1;const forced=[],gains=[];
 for(let j=a.length-1;j>=0;j--){
  if(hi[j]>K){if(a[j]>K)return Infinity;forced.push(j);K+=a[j];}
  else{K+=lo[j];gains.push(a[j]-lo[j]);}
 }
 gains.sort((x,y)=>y-x);let r=forced.length;
 for(const g of gains)if(K<B){K+=g;r++;}
 return K>=B?r:Infinity;
}
function brute(a,M,B){
 let best=Infinity;
 for(let bits=0;bits<1<<a.length;bits++){
   let K=1,r=0,ok=true;
   for(let j=a.length-1;j>=0;j--){
      const x=a[j],q=(bits>>j)&1;
      const l=q||!x?x:(x&1)||2,u=q||!x?x:M-((M-x)&1);
      if(u>K){ok=false;break;}K+=l;r+=q;
   }
   if(ok&&K>=B)best=Math.min(best,r);
 }
 return best;
}
let cases=0;
for(let M=0;M<=5;M++)for(let n=0;n<=4;n++){
 let a=[];
 function go(){
  if(a.length<n){for(let x=0;x<=M;x++){a.push(x);go();a.pop();}return;}
  for(let B=0;B<=1+a.reduce((s,x)=>s+x,0)+1;B++){
   if(certificate(a,M,B)!==brute(a,M,B))throw Error("optimality");cases++;
  }
 }
 go();
}

if(cases!==31490)throw Error("case count");
```
