# Adaptive signed follow-ups for the wheel amplitude reader

In the [mixed-sign CRT model](https://github.com/eliottcassidy2000/math/blob/1f3391ac0380401716714f8234e2a53b0c40dece/research/gilbreath-four-phase-crt-sign-erasure-sharp-height.md), first read the unsigned classes at primes 7,11,13,17,19, with amplitudes coprime to all five and to 15. Assume all reports are correct. After reading the unsigned class, buy up to k signed queries. Distinguish three models: choose the queried primes in advance; choose them as a set after seeing the unsigned class; choose them in a decision tree also using earlier signed answers.

The exact first height at which recovery is impossible in each model is:

| signed queries | primes fixed in advance | set chosen by unsigned class | feedback between signed reads |
|---:|---:|---:|---:|
| 0 | 1706 | 1706 | 1706 |
| 1 | 1726 | 5216 | 5216 |
| 2 | 2309 | 14177 | 14177 |
| 3 | 4756 | 32962 | 47863 |
| 4 | 46226 | 60737 | 105011 |
| 5 | 323324 | 323324 | 323324 |

If an entry is h, recovery is guaranteed through h−1. Five signed reports give ordinary CRT modulo 323323; the first pair is 1 and 323324, both admissible. The other entries are exact finite enumerations with replay below. These choices of reads are logical observers; a single physical band length does not necessarily supply any desired collection of signed primes.

## Why the three tests differ

An unsigned class is a set of sign words in {0,1}^5. Use sign zero for the smaller representative of its reported pair at each prime. Up to the attained height there are no duplicate sign words within a class (otherwise full CRT already fails). A set of signed reads works in one class iff projection onto those coordinates is injective. A globally fixed set must do so in every class. An adaptive tree chooses any splitting coordinate, and both restricted classes must be decodable with one fewer query. Each arriving amplitude enlarges just one class. Therefore maintaining these properties only in the changed class at each height suffices for exact first failures.

At height 32962 the obstruction to a class-dependent set of three queries is the unsigned class containing 358, 3569, 11017, 18376, 31961 and 32962. It still admits a three-query tree: read 7 first, then 17 on either branch. On the positive side of the sign bit at 7, use prime 13 or 11 for the third query, depending on the result at 17. On the other side two queries suffice. The tree in lower/upper sign order is
```
[7, [17,358,18376], [17,[13,11017,31961],[11,3569,32962]]].
```
At height 47863 there is instead a class of just five candidates that still cannot be separated in three signed queries: 4904, 6367, 22669, 32393, 47863. Thus list size ≤2^k does not ensure an actual tree exists using the named coordinates.

## Exact replay
```javascript
const P=[7,11,13,17,19], M=P.reduce((a,b)=>a*b)*15, G=(a,b)=>b?G(b,a%b):a;
const pop=x=>x.toString(2).replace(/0/g,"").length;
const masks=Array.from({length:32},(_,i)=>i);
const still=Array.from({length:5},(_,k)=>masks.filter(x=>pop(x)===k));
function tree(a,k){
 if(a.length<2)return true;
 if(!k||a.length>2**k)return false;
 return P.some((_,i)=>{
  const x=a.filter(s=>s>>i&1),y=a.filter(s=>!(s>>i&1));
  return x.length&&y.length&&tree(x,k-1)&&tree(y,k-1);
 });
}
const C=new Map(), fixed=[], selected=[], adaptive=[];
for(let h=1;h<=105011;h++){
 if(G(h,M)!==1)continue;
 let s=0;
 const key=P.map((p,i)=>{const r=h%p;if(2*r>p)s|=1<<i;return Math.min(r,p-r);}).join(",");
 const a=C.get(key)??[];a.push(s);C.set(key,a);if(a.length===1)continue;
 const good=z=>new Set(a.map(x=>x&z)).size===a.length;
 for(let k=0;k<=4;k++){
  if(!fixed[k]){still[k]=still[k].filter(good);if(!still[k].length)fixed[k]=h;}
  if(!selected[k]&&!masks.some(i=>pop(i)===k&&good(i)))selected[k]=h;
  if(!adaptive[k]&&!tree(a,k))adaptive[k]=h;
 }
}
if(fixed.join()!=="1706,1726,2309,4756,46226"||
   selected.join()!=="1706,5216,14177,32962,60737"||
   adaptive.join()!=="1706,5216,14177,47863,105011")throw Error("thresholds");
```

This extends the [list-size observer](https://github.com/eliottcassidy2000/math/blob/4c9145640ca1171d3b300829b80bbd4c781cca40/research/gilbreath-crt-sign-erasure-list-size-height-thresholds.md) by asking which named observations split its list. It complements, but does not use the same cost model as, the [one-lie sign-upgrade bank](https://github.com/eliottcassidy2000/math/blob/da8a7aef8907bddd0151c92ea8406e793e9f6316/research/gilbreath-wheel-sign-recovery-one-lie-and-upgrade-budget.md) and the [binary pooled-observer calculation](https://github.com/eliottcassidy2000/math/blob/61db3cb9d2612c44484262231dbb5600c4e446fd/research/gilbreath-dense-scale-shifted-marks-odd-budget-and-transfer.md). This is finite modular recovery, not a statement about actual prime starts.
