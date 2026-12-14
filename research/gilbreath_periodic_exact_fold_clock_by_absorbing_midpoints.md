# An exact fold-by-fold reset clock for any periodic Gilbreath block

The [recurrent interval criterion](https://github.com/eliottcassidy2000/math/commit/9620ed314f7e363bd33fe9602693bd93f4463b87) detects permanent obstructions. The [adjacent-pair clock](https://github.com/eliottcassidy2000/abstract-structures/blob/b7db29dfaa00f51bc18e8ba5a9f52a173b498c48/abstract-concepts/gilbreath-periodic-adjacent-driver-exact-pair-reset.md) gives exact times at pair boundaries, and the [sparse alphabet note](https://github.com/eliottcassidy2000/math/commit/7ec2a727e7d09d5a7e1225b5d7867c872f7b1d03) identifies a midpoint as the collision state of a single pair. Together they give a fixed-size clock for the first actual fold that resets an arbitrarily large entrance interval.

Take a nonzero periodic driver word. If its sum is odd, double it to make the working block have even sum S; let B be its number of folds. For residues r=1,…,S, precompute t(r), the first time the orbit from r hits zero under repeated folds h↦|h−e|; make zero absorbing and set t(r)=∞ if zero is never reached. The phase and height state space is finite (at most BS positive states), since every driver is at most S. At original entrance ceiling D≥2 the first reset occurs after exactly
```
max [ B floor((D−1−r)/S) + t(r) ],
   over 1≤r≤min(S,D−1) with r+D odd.
```
For D≤1 the entrance is already a singleton. In particular, on either entrance parity, once D−1≥S either the clock is infinite forever or increasing D by S adds exactly B folds. Computing the finite hitting times by storing state successors and classifying cycles needs O(BS) operations; a single query in D needs at most S terms.

**Proof.** Consider each pair of consecutive entrance heights separately. While the pair is distinct its two heights are exactly two apart. If it has midpoint h, a driver unequal to h leaves the pair two apart with midpoint |h−e|, and a driver equal to h merges the pair. Those are exactly the first-zero rules; a merged pair cannot split again. The entire entrance image is a singleton exactly when all original adjacent pairs have merged, by transitivity of equality; no assertion about monotone image order is needed. The adjacent midpoints at entrance are precisely the positive integers of parity opposite to D through D−1.

Write an initial midpoint as kS+r with 1≤r≤S. While its boundary value exceeds S, every fold in the next full block is a strict subtraction: the initial value exceeds the sum of all those drivers. After k blocks it is r at the original phase, with no intervening hit. Thus its merge time is kB+t(r). Even S preserves midpoint parity across representatives; the largest k for each represented r is floor((D−1−r)/S), so the maximum over initial midpoints gives the formula. An infinite term is a concrete adjacent pair that never merges.

For D=27 and word (2,3), the clock gives 13 individual folds, one before the seven-pair boundary. For D=4 and (2,5) it is infinite. This is about given periodic words, not their supply in an actual prime array.

## Exact replay

The code compares the midpoint clock with direct set iteration, including infinite cases, over 22,620 pairs of entrance ceilings and short words.
```js
function first(D,W) {
 const P=W.reduce((s,e)=>s+e,0)%2?W.concat(W):W;
 const S=P.reduce((s,e)=>s+e,0);
 if(D<2)return 0;
 if(!S)return Infinity;
 let ans=0;
 for(let r=1;r<=Math.min(S,D-1);r++)if((r+D)%2){
  let h=r,j=0;const seen=new Set;
  while(h){const id=h*P.length+j%P.length;
   if(seen.has(id))return Infinity;
   seen.add(id);h=Math.abs(h-P[j++%P.length]);
  }
  ans=Math.max(ans,P.length*Math.floor((D-1-r)/S)+j);
 }
 return ans;
}
let checks=0;
for(let b=1;b<=4;b++)for(let m=0;m<5**b;m++){
 const W=Array.from({length:b},(_,j)=>Math.floor(m/5**j)%5);
 for(let D=2;D<=30;D++){
  let s=Array.from({length:Math.floor(D/2)+1},(_,i)=>D%2+2*i), j=0;const seen=new Set;
  while(s.length>1){const id=[j%W.length,...s].join();
   if(seen.has(id)){j=Infinity;break;}
   seen.add(id);s=[...new Set(s.map(x=>Math.abs(x-W[j%W.length])))].sort((a,b)=>a-b);j++;
  }
  if(first(D,W)!==j)throw Error([D,W,first(D,W),j]);
  checks++;
 }
}
console.log(checks,first(27,[2,3]),first(4,[2,5]));
```
