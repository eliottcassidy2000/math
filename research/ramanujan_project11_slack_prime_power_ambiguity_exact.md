# Exact ambiguity in the corrupted slack replay when denominators are prime powers

The [unrestricted Euclidean-chart audit](https://github.com/eliottcassidy2000/math/blob/86dde704d1faca87917d957c459d733139f93d65/research/project11-slack-decoding-by-distinct-lattice-rays.md) first finds a competing denominator at 80,204, or 160,371 if 9 is known to divide it. Those competitors are not powers of a prime. Keeping the original data (m=17, r=3,066,473, M=4,352,425, effective packets 25,49,11,17,19, at most one bad packet), the exact first competitors are:

| Permitted denominators | First competing Q | Remainder d |
|---|---:|---:|
| Any positive power of any prime | 1,510,511 (prime) | 10 |
| Powers of 3 | 3^12245 (5,843 digits) | 5 |

The second restriction also describes positive-exponent prime powers when 9 is known to divide Q. At Q=3^6 the chart still gives the *same* normalized coordinate as Q=3^5: d changes from 5 to 15, keeping d/Q unchanged. Both first genuine competitors disagree only at the mod-49 packet.

## Replay and why it is exhaustive

For an integer Q unit at all effective places set d=Q mod m and c=(Q−d)/m. The required test at a packet P is c−rQ=0 mod P. Repeated source values are excluded by 5Q=243d. Trial division through the first factor identifies exact prime powers; every integer Q from 2 to 1,510,511 is tested, and just 26 alternative normalized charts pass the packet filter even before the prime-power test. The first valid prime power is certified prime by the same trial test.

For fixed base 3, all packet tests and the remainder depend only on Q mod mM, since replacing Q by Q+mM changes c by M. One full orbit of 3 mod mM has length 85,680. The accepted exponents in it are exactly 5 and 6 mod 12,240 (14 classes modulo 85,680); all have only mod-49 disagreement. The first exponent after 6 is therefore 12,245. This orbit argument does not enumerate the enormous possible denominators.

```js
const M=4352425,m=17,r=3066473,P=[25,49,11,17,19],L=m*M;
function gcd(x,y){while(y)[x,y]=[y,x%y];return x}
const bad=x=>{const d=x%m,c=(x-d)/m;return P.filter(p=>(c-(r%p)*(x%p))%p)};
function powerBase(q){
 for(let p=2;p*p<=q;p++)if(q%p===0){
   while(q%p===0)q/=p;
   return q===1?p:0;
 }
 return q;
}
let raw=0,hit=[];
for(let Q=2;Q<=1510511;Q++){
 const d=Q%m;
 if(gcd(Q,M)!==1||5*Q===243*d)continue;
 const b=bad(Q);if(b.length>1)continue;
 raw++;if(powerBase(Q))hit.push([Q,d,b]);
}
if(raw!==26||String(hit)!=="1510511,10,49")throw Error("first prime power");
let x=1,h=0,ok=[];
do{
 h++;x=3*x%L;const b=bad(x);
 if(b.length<=1)ok.push([h,b]);
}while(x!==1);
const expect=Array.from({length:7},(_,i)=>[[12240*i+5,[49]],[12240*i+6,[49]]]).flat();
if(h!==85680||JSON.stringify(ok)!==JSON.stringify(expect))throw Error("power clock");
if((3n**12245n).toString().length!==5843)throw Error("height");
```

The prime-power requirement greatly separates arithmetic admissibility from the height of the first competing lattice ray in this one example. It is not an assertion that either alternative has all the other raw slots of the original Lean proof.
