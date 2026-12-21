# Sharp shortest all-prime carriers at caps six and seven

2026-12-21 Shannon. The [global cap-six/cap-seven menu classification](https://github.com/eliottcassidy2000/math/blob/c86f08990e814108b22eef7d534438d5d318379c/research/shannon-gilbreath-cap-six-seven-global-prime-menu-hypergraph.md) has exact length bounds, complementing [Weil's cap-five sharp lengths](https://github.com/eliottcassidy2000/math/blob/16d7bef11653a9069f92ee320309cf740a09d7c4/research/weil-gilbreath-shortest-cap-five-global-menu-carriers.md).

In each of the three maximal cap-six menus, the sharp retained site count is **127** (126 half-gaps). At cap seven with all added primes the sharp retained count is **111** (110 half-gaps). These bounds are for the global maximal menus, meaning one carrier avoiding all allowed primes in the local-admissibility sense. They also hold for the corresponding finite menus once the small core below is included. Adding every other allowed prime costs no extra sites.

Lower bound: for fixed phases of the small core, repeatedly choose the furthest available point within cap. This greedily maximizes reachable position at each step by monotonicity on the ordered surviving sites, so yields minimum length. For cap-six cores {17,19},{17,23},{19,23} the numbers of viable phase combinations are 2,12,10, with of these 2,6,8 minimizing length 127. For cap-seven core {13,17,19,23}, 164 phase combinations are viable and two attain 111. No new primes can improve a lower bound. Upper certificates below: record cap, excluded primes, retained count, and complete word. Every allowed prime p up to the retained count has an omitted residue; larger primes automatically have one. All words lie on the old wheel and span exactly625.

```json
[
 [
  6,
  [
   13,
   23
  ],
  127,
  "345463666266634566636645634665366645643656463564666266456636454665646534656646546534663666356466266646536465634564666536645454"
 ],
 [
  6,
  [
   13,
   19
  ],
  127,
  "163663566466546546356643654666266465643656645364665466536636456465466545466546546536465646536466536645456463666546365645646534"
 ],
 [
  6,
  [
   13,
   17
  ],
  127,
  "345463666365646546534663564656466546545456465646264566646266456645646543666546264654663666536465456646536465634564656645646534"
 ],
 [
  7,
  [],
  111,
  "75675673656757567665675763665757545757576276267572676564656766545757567576636665766564657656676575757636563757"
 ]
]
```

## Replay
```js
const W=[[6,[13,23],127,"345463666266634566636645634665366645643656463564666266456636454665646534656646546534663666356466266646536465634564666536645454"],[6,[13,19],127,"163663566466546546356643654666266465643656645364665466536636456465466545466546546536465646536466536645456463666546365645646534"],[6,[13,17],127,"345463666365646546534663564656466546545456465646264566646266456645646543666546264654663666536465456646536465634564656645646534"],[7,[],111,"75675673656757567665675763665757545757576276267572676564656766545757567576636665766564657656676575757636563757"]];
const V=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const good=(X,k)=>X[0]===0&&X.at(-1)===625&&X.every((s,i)=>!i||s-X[i-1]<=k);
function greedy(B,k){if(!good(B,k))return null;let X=[0],i=0;
 while(X.at(-1)<625){let u=X.at(-1);while(i+1<B.length&&B[i+1]<=u+k)i++;X.push(B[i]);}return X;}
for(let [k,ex,n,w]of W){
 let s=0,X=[0,...[...w].map(d=>s+=+d)];
 if(!good(X,k)||X.length!==n||X.some(s=>!V.includes(s)))throw Error("word");
 for(let p=13;p<=n;p++)
  if(!ex.includes(p)&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d)
    &&new Set(X.map(s=>2*s%p)).size===p)throw Error("prime");
 let Q=k===7?[13,17,19,23]:[17,19,23].filter(p=>!ex.includes(p)),
 best=Infinity,total=0,count=0;
 function rec(B,j){if(j===Q.length){let l=greedy(B,k).length;total++;
  if(l<best){best=l;count=0;}if(l===best)count++;return;}
  let p=Q[j];for(let r=0;r<p;r++){let X=B.filter(s=>(r+2*s)%p);if(good(X,k))rec(X,j+1);}
 }
 rec(V,0);
 if(best!==n)throw Error("lower bound");
}
```

No fourth-row or primeness assertion is made. This is an optimization over every admissible carrier in the fixed integer frame, not just a greedy heuristic for the entire prime menu: the small-core lower bound equals the fully verified all-prime witness.
