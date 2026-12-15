# The next sharp-width torsion tent has three scale slopes

In the [mod-five sharp-width tent](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md), the leading admissible span has two slopes, depending on divisibility of the scale by 3. In the **mod-seven** tent, the exact eventual slopes are **176, 170, and 78**: the prime 5 adds a third regime. The mod-three tent has slopes **48 and 16**. These are exact for the prescribed tent family, not for all signed chambers with the same torsion, and not prime occurrences.

## Enumerate the wheel-divisor patterns, not the scales

For the [width-sharp third-fold tent](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md), let the first-fold half-gap magnitudes be
\[
s(0,1,\ldots,d,d,\ldots,1,0).
\]
For each of its \(2^{2d}\) strict sign words on the nonzero increments form the primitive profile \(z\) by signed integration, then translate its minimum to zero. The actual half-gaps are \(h_i=m+sz_i\), \(m\ge1\); the span is \(2s\sum_i z_i+2(2d+3)m\).

There are \(2d+4\) prime labels, so only odd wheel primes \(q\le 2d+4\) can obstruct (parity passes on odd labels). If \(q\mid s\), the necessary and sufficient condition at that wheel is \(m=0\bmod q\), since the number of labels is at least \(q\). Otherwise the wheel reads solely the normalized shift \(u=m/s\bmod q\); check which \(u\) keep the cumulative offsets from filling the field. For each sign word, record the wheels at which *no* normalized shift works. A word is admissible at some shift for a given scale if and only if these wheels are all among the divisors of the scale. The forward direction is the wheel test, and the reverse direction is CRT. In particular the leading-slope search needs only the finite family of wheel-divisor masks, not the full residue period.

Here are the minimal shape sums from the exact enumeration. Each sign word is indexed in the same low-bit-first convention as the mod-five source; the plateau ties have no sign bit.

| Tent | Scale regime | Minimal shape sum | All minimizing words |
|---|---|---:|---|
| \(d=3\) | \(3\nmid s\) | 24 | 8, 59 (reversals) |
|  | \(3\mid s\) | 8 | 11 |
| \(d=5\) | \(3\nmid s\) | 31 | 87 |
|  | \(3\mid s\) | 25 | 155 |
| \(d=7\) | \(3\nmid s,\ 5\nmid s\) | 88 | 12700 |
|  | \(3\nmid s,\ 5\mid s\) | 85 | 1639 |
|  | \(3\mid s\) | 39 | 9558 |

The mechanism is visible in the mod-seven optimal profiles. Word 1639 misses all five-wheel shifts at unit scales and thus becomes available only at \(5\mid s\). Word 9558 misses all three-wheel shifts at unit scales and beats both others once \(3\mid s\). The two missing sets are different; no additional leading-slope change comes from 7, 11, 13, or 17. For the three mod-seven words in table order the numbers of allowed normalized shifts at \(q=3,5,7,11,13,17\) are respectively \((1,2,2,9,13,17),(1,0,1,10,13,17),(0,1,3,11,12,17)\).

Let \(P_d\) be the product of the odd wheel primes up to \(2d+4\), namely 105, 15015 and 255255 for the three rows of tent sizes. CRT gives a positive shift at most \(P_d\) for a minimum-slope word. Once \(s>(2d+3)(P_d-1)\), no word whose shape sum is even one larger can make up the difference by reducing its shift. This gives exact eventual formulas: multiply the table's shape sum by \(2s\) and add \(2(2d+3)\) times the least positive CRT shift from its minimizing words. The shift depends on \(s\bmod P_d\). The cutoff given here is sufficient; these are not new sharp-cutoff claims. Reversing a profile reverses its offset list up to reflection about its full span, so 8 and 59 have the same shift masks.

## Exact replay

```js
function test(p){
 const m=2*p+3,primes=Array.from({length:m},(_,i)=>i+2).filter(q=>q>2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(q))-1)},(_,i)=>i+2).every(d=>q%d));
 const L=1<<primes.length, A=Array.from({length:L},()=>[Infinity,[]]), inc=[...Array(p+1)].map((_,i)=>i);
 inc.push(...[...inc].reverse()); 
 let profiles=0;
 for(let w=0;w<2**(2*p);w++){
  let z=[0],i=0;
  for(let a of inc)z.push(z.at(-1)+(a?((w>>i++&1)?a:-a):0));
  let mn=Math.min(...z);z=z.map(a=>a-mn);let T=z.reduce((x,y)=>x+y);
  let need=0;
  for(let j=0;j<primes.length;j++){
   let q=primes[j],ok=false;
   for(let u=0;u<q&&!ok;u++){
    let R=1,t=0;for(let a of z){t=(t+2*(u+a))%q;R|=1<<t;}
    ok=R!==(1<<q)-1;
   }
   if(!ok)need|=1<<j;
  }
  for(let mask=0;mask<L;mask++)if((mask&need)===need&&T<=A[mask][0]){
   if(T<A[mask][0])A[mask]=[T,[]];A[mask][1].push(w);
  }
  profiles++;
 }
 let groups={};
 for(let mask=0;mask<L;mask++){let key=JSON.stringify(A[mask]); (groups[key]??=[]).push(mask);}
 return {p,primes,groups,profiles};
}
const expected={
  3:{"[24,[8,59]]":4,"[8,[11]]":4},
  5:{"[31,[87]]":16,"[25,[155]]":16},
  7:{"[88,[12700]]":16,"[85,[1639]]":16,"[39,[9558]]":32}
};
for(const d of [3,5,7]){
 const {groups}=test(d);
 if(Object.keys(groups).length!==Object.keys(expected[d]).length)throw Error("length");
 for(const [key,masks] of Object.entries(groups)){
  if(masks.length!==expected[d][key])throw Error(key);
  const wants=JSON.parse(key)[0];
  for(const mask of masks){
   const predicted=d===3?(mask&1?8:24):d===5?(mask&1?25:31):(mask&1?39:mask&2?85:88);
   if(wants!==predicted)throw Error(String(mask));
  }
 }
}
```

The divisor mask is enough for the slope but not the finite correction. The recorded normalized shifts are what make the correction a refined CRT quantity.