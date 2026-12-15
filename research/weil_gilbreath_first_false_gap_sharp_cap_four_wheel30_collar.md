# A sharp four-gap wheel-30 collar after the first false prime

The [two-unit false entrance](https://github.com/eliottcassidy2000/each-problem/commit/84f162f169a7506900de81c6849672d2a7b77d76) leaves the next gap potentially large. The [long small-gap collar](https://github.com/eliottcassidy2000/each-problem/blob/db548f1287861b66bd3a316f6a16e389a4911e65/gilbreath/anchored-moment-alias-minimal-fake-gap-and-wheel-collar.md) allows gaps up to ten. Here use the stricter and sharp cap **four** on wheel 30. Keep the actual primes through 131, and then append
```
133, 137, 139, 143.
```
The first false label is 133=7×19. The four gaps are 2,4,2,4. They all pass wheel 2,3,5, and this is the **longest possible** wheel-30 unit collar starting with a gap of two and using only positive gaps at most four. Then there is a large synthetic gap. With a common arithmetic ramp and one late edit, all dyadic depths at least 1,024 give the same exact apices **1 and 1,647**, matching total gap sum and gaps mod 16.

## Why four is sharp

The possible reduced starting classes for a first gap 2 mod 30 are 11,17,29. From 11 the legal subsequent steps with cap four are exactly 4,2,4, ending at 23, which cannot step to either 25 or 27. From 17 the maximum total is two and from 29 it is one. In particular this is a statement about the unit wheel, not an upper bound on consecutive prime gaps.

## Join a periodic left strip to an exact right pulse

After 143 append arithmetic gaps C,2C,3C,… with C=1680. Let s=35 be the number of gaps up to 143. Row two of the unedited tape is a finite strip through index s−1 with value 4 there and zero afterward: the last pre-ramp gap is 4, and the later first differences are constant C. The strip evolves by adjoining one zero on the right and taking absolute differences. Its finite replay has entry row 510 and period 64. At dyadic rows n≥1024 the phase is n≡0 mod 64 and its first value is 1. This uses exact recurrence, not a heuristic that terminal 4 automatically cools to 1.

Edit the two final gaps at indices n−1 and n by −C and +C. The ramp remains increasing in that region. In row two the edit therefore creates exactly the two rightmost values C,3C, in that order; they are the absolute values of the signed second differences, not a double absolute fold of the edit in isolation. In reverse order the two-cell pulse evolves by adjoining zero on the right: (3C,C)→(2C,C)→(C,C)→(0,C)→(C,C). At row t=n−s−2 the left strip and that pulse are still separated by one zero. The row is the periodic left block, a zero, and the two right entries in forward order. Since t≡27 mod 64 and t is odd at the dyadic depths, one fixed fold of s+3 entries gives 1,647 for all of them. The code also folds both full tapes at two depths as an independent check.

## Residue scope

From 143 the baseline labels are a quadratic in the gap index. At primes 2,3,5,7 the arithmetic increment and final edit are divisible by the prime (all but the first three appended labels have the same residue as 143). The three earlier appended labels together with 143 occupy at most four classes; directly the whole new tail is admissible at 2,3,5,7, and its labels are units at 2,3,5. At any odd prime p≥11, the quadratic image takes at most (p+1)/2 classes (constant if p divides C). Adjoining three exceptional early labels and the one label changed by the cumulative edit still leaves a missing class. This concerns the appended tail, not the true prefix with its small prime exceptions.

The [prime-gap admissibility atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) separates the unit test from actual primality. The [periodic cooling theorem](https://github.com/eliottcassidy2000/math/blob/0ff511455718070268ae04dabb96451a784c85cf/research/gilbreath-cooled-prefix-dyadic-period-and-rule90-time.md) explains why an exact finite strip can eventually stabilize at dyadic times, while the [signed proxy comparison](https://github.com/eliottcassidy2000/math/blob/d6af98c62a9f460b15798c98ba9c29358737a7cf/research/gilbreath-frozen-prefix-diagonal-error-polynomial-scale.md) keeps the entry sign. The large ramp gap after 143 and the composite first false label mean no actual consecutive-prime result follows.

```js
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true}
const P=Array.from({length:132},(_,i)=>i).filter(prime), C=1680;
const a=P.slice(1).map((x,i)=>x-P[i]).concat([2,4,2,4]),s=a.length;
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function fold(x){while(x.length>1)x=D(x);return x[0]}
const states=[],seen=new Map();
let z=D(D(a.concat([C,2*C]))),u=2;
while(!seen.has(z.join())){seen.set(z.join(),u);states[u++]=z;z=D(z.concat(0))}
const start=seen.get(z.join()), period=u-start;
if(String([s,start,period,states[512][0],states[539][0]])!=="35,510,64,1,1")throw Error("cycle");
const at=t=>states[start+(t-start)%period];
function fast(n){
 const t=n-s-2;
 if(t<start||t<5)throw Error("too early");
 return [at(n)[0],fold(at(t).concat([0,C,t%2?0:C]))];
}
for(const n of [1024,2048]){
 const v=a.slice();while(v.length<=n)v.push(C*(v.length-s+1));
 const w=v.slice();w[n-1]-=C;w[n]+=C;
 const labels=g=>{const L=[2];for(const x of g)L.push(L.at(-1)+x);return L;};
 const both=labels(v).slice(P.length).concat(labels(w).slice(P.length));
 if(both.some(x=>[2,3,5].some(p=>x%p===0)))throw Error("wheel");
 if(v.some((x,i)=>x<=0||w[i]<=0||(w[i]-x)%16)||v.reduce((a,b)=>a+b)!==w.reduce((a,b)=>a+b))throw Error("gaps");
 if(String([fold(v),fold(w)])!==String(fast(n))||String(fast(n))!=="1,1647")throw Error("apex");
}
const wheel=[1,7,11,13,17,19,23,29];
function run(r){
 const L=[0];for(const d of [2,4])if(wheel.includes((r+d)%30))L.push(1+run((r+d)%30));
 return Math.max(...L);
}
const histories=wheel.filter(r=>wheel.includes((r+2)%30)).map(r=>[r,1+run((r+2)%30)]);
if(String(histories)!=="11,4,17,2,29,1")throw Error("sharp collar");
```
