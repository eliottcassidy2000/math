# The depth-eight six-versus-zero split occurs at consecutive primes

For the mod-three chart **2212211211**, the [shortest admissible half-span with an apex divisible by six](https://github.com/eliottcassidy2000/math/commit/7dfd7ba2f78dc8c7cbdce7222f62ec495101eccb) is 25, with no zero at that span. It actually occurs: the ten consecutive primes from **20638938539** to **20638938589** have offsets

    0,18,20,24,30,32,38,42,44,50

from the first. Their half-gaps are (9,1,2,3,1,3,2,1,3) and the folded apex is 6. Trial division proves the ten primes; the other 16 odd offsets in the interval, in increasing order, have factors

    13,3,5,421,3,7,17,3,3,5,3,3,5,3,3,17

respectively. All even integers there are automatically composite. The smallest exact-zero span is still larger, with the earlier consecutive-prime witness 783743–783799 of half-span 28. This exception concerns a local prime window, not the prime-2 wall.

## Why the small wheel separates the two minima

The least positive half-gap vector for the chart is (3,1,2,3,1,3,2,1,3), sum 19. At sum 25, distribute two extra units of size 3 among its nine positions. There are 45 distributions. The five-wheel alone kills all 27 that fold to zero. The only two distributions folding to a nonzero multiple of six add both units at the first or last endpoint, which are reflected words. They survive both the five- and seven-wheel; the complete eight-survivor spectrum is in the [220-case census](https://github.com/eliottcassidy2000/math/commit/efb3c4a08effa963965a791cde569c9a4c919b3f).

## Forcing consecutive occurrence by a CRT filter

For the forward offsets (0,6,8,12,18,20,26,30,32,50), the marked primes require start 11 mod 210, and the only unmarked even offsets not already covered by 3, 5, 7 are 2,36,42,48. A single allowed class of an extra prime can cover two of these only at 17 (2,36) or 23 (2,48): the pairwise differences prove this, and the two possible pairs intersect. Therefore at least three extra primes are needed for a pure divisibility cover. Through 17 the only pair is (2,36); 11 cannot hit either of 42,48 without hitting a marked offset, so the smallest possible largest extra prime is 19. One such cover is start 298841 mod 881790 (extra classes 10 mod 13, 15 mod 17, 9 mod 19).

The smallest extra modulus product is instead 11·13·23: the alternative using 17 needs at least 13 and 19, and four extra primes already have larger product. The exact forward progression is **94091 mod 690690** (extra classes 8 mod 11, 10 mod 13, 21 mod 23); reflection gives **596549 mod 690690** for the reverse word. On either progression, if the ten designated offsets are prime and the start is above 23, they are necessarily consecutive. This is a CRT guarantee of no unwanted primes, conditional on primality at the ten designated positions, not an infinitude theorem. The actual witness above uses a different cover (421 eliminates the hard +8 slot).

## Certificate

```js
const ok=x=>{if(!x)throw Error("certificate");};
const D=a=>a.length===1?a[0]:D(a.slice(1).map((v,i)=>Math.abs(v-a[i])));
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
const start=20638938539,forward=[0,6,8,12,18,20,26,30,32,50],backward=forward.map(x=>50-x).reverse();
const p=backward.map(v=>start+v),g=p.slice(1).map((v,i)=>(v-p[i])/2);
ok(p.every(prime)&&p.map(n=>n%3).join("")==="2212211211"&&D(g)===6);
const missing=Array.from({length:24},(_,i)=>2*i+2).filter(d=>!backward.includes(d));
const factors=[13,3,5,421,3,7,17,3,3,5,3,3,5,3,3,17];
ok(missing.length===factors.length&&missing.every((d,i)=>(start+d)%factors[i]===0));
const base=[3,1,2,3,1,3,2,1,3];let zero=0,six=0,other=0;
for(let i=0;i<9;i++)for(let j=i;j<9;j++){
 const a=base.slice();a[i]+=3;a[j]+=3;
 let s=0;const x=[0,...a.map(v=>(s+=2*v))],v=D(a);
 if(v===0){zero++;ok(new Set(x.map(y=>y%5)).size===5);}
 else if(v%6===0){six++;ok(i===j&&(i===0||i===8));}
 else other++;
}
ok(zero===27&&six===2&&other===16);
for(const [r,m,qs,o] of [[298841,881790,[2,3,5,7,13,17,19],forward],[94091,690690,[2,3,5,7,11,13,23],forward],[596549,690690,[2,3,5,7,11,13,23],backward]]){
 ok(qs.reduce((a,b)=>a*b,1)===m);
 for(let d=0;d<=50;d++)ok(qs.every(q=>(r+d)%q!==0)===o.includes(d));
}
```
