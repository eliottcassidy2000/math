# Width eight: the weak right-midpoint prime-wheel frontier

Use positive half-gaps, right-minus-left comparisons nonnegative except for one strict reversal at (4,3). This is the right-hand [quadratic-height reference](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md), not the strict chamber studied in the orientation comparison. Impose actual local prime admissibility on the nine endpoint offsets (cumulative sums of twice the half-gaps). The exact frontier, in ordinary gap units, is:

| maximum gap | total span | half-gap tape | nine endpoint matches through 20M |
|---:|---:|---|---:|
|60|284|15,15,15,15,15,16,21,30|2|
|78|260|3,6,9,12,15,19,27,39|3|
|84|224|4,5,6,7,9,14,25,42|3|
|108|220|2,3,4,5,6,10,26,54|1|

Each displayed tape is the unique tape at its cost pair. **None** of those nine endpoint matches is a consecutive-prime packet. For example, the shortest tape has one endpoint match, starting at 19, but 31 falls between the designated endpoints 29 and 37. Thus its endpoint constellation is not the requested consecutive gap pattern.

## Exact frontier replay

Write the four nonnegative Newton coefficients above the reversal as a,b,c,e, with a+3b+3c+e>0. With B≥0 set z=B+2c+e. The depth-3 row is (z,z+a,z+2a+b,z+3a+3b+c,B). Reverse each preceding comparison row by prefix sums, with respective initial constants C2,C1,C0, where C0≥1 and the others are nonnegative. This parametrizes all tapes injectively.

In parameter order (a,b,c,e,B,C0,C1,C2), the half-span and peak coefficient rows are respectively (52,22,142,69,70,8,28,56) and (31,15,71,34,35,1,7,21). Start from the admissible witness of half-span 110 and half-peak 54. To find its competitors it suffices to enumerate the two coefficient simplices: span≤110 or peak≤54. The counts before the wheel are 75 and 339; the counts after are 1 and 18. Remove dominated pairs to get the table. The exact wheel test is omission of one residue mod each of 3,5,7; 2 is automatic and primes above 9 have too many classes to be covered by nine offsets.

Compact replay of the frontier (JavaScript):
```js
const S=[52,22,142,69,70,8,28,56], H=[31,15,71,34,35,1,7,21];
const pool = new Map();
for(const [w,cap] of [[S,110],[H,54]]) {
  let x=Array(8).fill(0), raw=0, live=0;
  function walk(i,cost) {
    if(i<8) {
      for(let j=(i===5?1:0); cost+j*w[i]<=cap; j++){
        x[i]=j; walk(i+1,cost+j*w[i]);
      }
      return;
    }
    const [a,b,c,e,B,C0,C1,C2]=x;
    if(!a&&!b&&!c&&!e) return;
    raw++;
    let z=B+2*c+e, g=[z,z+a,z+2*a+b,z+3*a+3*b+c,B];
    for(const C of [C2,C1,C0]){
      const h=[C]; for(const v of g) h.push(h.at(-1)+v); g=h;
    }
    const q=[0]; for(const v of g) q.push(q.at(-1)+2*v);
    if([3,5,7].some(p=>new Set(q.map(v=>v%p)).size===p)) return;
    live++; pool.set(g.join(),[g.at(-1)*2,q.at(-1),g]);
  }
  walk(0,0); console.log(raw,live);
}
const data=[...pool.values()];
console.log(data.filter(([h,s])=>!data.some(([a,b])=>a<=h&&b<=s&&(a<h||b<s))));
```

As a separate check, an Eratosthenes pass through 30,000,000 (endpoints at or below the cap) yielded 67 eight-gap windows with nondecreasing gaps, only one with every comparison through depth 3 nonnegative, and none passing the named depth-4 reversal with the other comparisons nonnegative. This finite search rules out the entire weak right-hand chamber through that cap, not just the four frontier tapes, but does not imply a global obstruction.
