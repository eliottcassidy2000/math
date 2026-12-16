# The one-minority-tie cubic packet: spans 96 and 462

Start from the [actual one-minority-tie witness](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md), rather than the [strict minimum-price packet](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md). There are two meanings of “one comparison relaxed.”

1. With exactly two live minority reversals and one minority tie, allowing ties at majority sites, the exact wheel-admissible minimum physical span is **96**, unique up to reflection. The given consecutive-prime example already realizes the minimum.
2. If all other comparisons must be strict, the exact wheel-admissible minimum is **462**, unique up to reflection. It has two live minority reversals and exactly one tie anywhere. I found no consecutive-prime realization of the shortest second template through 10^8. This is not an exclusion for later starts or longer templates.

Use increasing-orientation half-gaps, comparison row 1 immediately below the half-gaps, and zero-based column. For both optima the selected minority labels are (4,0),(4,3),(6,1), and the tie is (4,0). The half-gap tapes are respectively
```
1,2,3,4,5,6,10,17
1,2,4,8,15,28,60,113
```
Their row 4 signed differences are (0,0,3,−3) and (0,2,10,−11); row 6 is (3,−3) and (6,−7). The final signed difference is respectively zero and one. The first tape is the reflection of the actual consecutive gap block at 668374957 in the earlier certificate: in the actual orientation it is (4,3) that ties. The second offsets are (0,2,6,14,30,60,116,236,462), with allowed odd starts 137 and 167 mod 210; the reflected starts are 1 and 31 mod 210. A sieve of the shortest second tape for starts ≥11 and endpoints ≤10^8 found 7 endpoint hits as written and 2 reflected. The best have 14 and 23 intervening unmarked primes respectively. For both orientations the starts 3,5,7 fail direct endpoint primality, so nothing is lost by that start cutoff.

## Exact finite certificate

Reflect to make the majority direction nonnegative. The minimum-sign cubic labels have row-4 pair {0,3} or {1,2}, and one row-6 label. This is the same eight-label characterization as in the source (four after orienting). The first three comparison rows are nonnegative, including ties. Their whole inverse is obtained from row 3, written (a,b,c,d,e), by three consecutive prefix sums starting at q≥0, y≥0, x≥1. The half-span is exactly
```
35a+20b+10c+4d+e+56q+28y+8x.
```
Thus the bounded enumeration is exhaustive, even when the shallower rows contain ties. A tie in the first three comparison rows is a zero in the row of magnitudes; the strict-only test needs merely decide if at least one such zero exists. These rows have respective zero-existence checks y=0, q=0, and at least one zero among a,…,e. The other tie locations are read directly. Test wheel residues on the nine offsets for 3,5,7; parity is automatic, and a larger prime cannot fill all residue classes. Bounded minima with exactly one tied minority site, by marked row-4 pair, row-6 column, tied site, and physical span:
```
{0,3}  0  (4,0) 140      {0,3}  0  (6,0) 198
{0,3}  1  (4,0)  96      {0,3}  1  (6,1) 200
{1,2}  0  (6,0) 444      {1,2}  1  (6,1) 444
{1,2}  1  (4,1) 276
```
Unlisted classes have no wheel-admissible tape through span 602; this does not assert impossibility. In particular (4,3) never serves as the tie in that oriented cutoff; the apparent contrary real-prime example changes columns when reflected. For the alternate (4,0) class, moving the row-6 mark to the other column costs 44 in the weak model.

```js
function run(cap) {
const sites=[[[4,0],[4,3]],[[4,1],[4,2]]],w=[35,20,10,4,1], a=[0,0,0,0,0], win={};
const lift=(t,b)=>{const z=[b];for(const q of t)z.push(z.at(-1)+q);return z};
const wheel=g=>{let e=[0];for(const x of g)e.push(e.at(-1)+2*x);
return [3,5,7].every(p=>new Set(e.map(x=>x%p)).size<p);};
function take(g,s,key) { const b=win[key];if((b&&s>b[0])||!wheel(g))return;if(!b||s<b[0])win[key]=[s,g,1];else if(s===b[0])b[2]++; }
function finish(rem){
let t=a.slice(), signed={};let shallow=a.filter(x=>!x).length;
for(let i=4;i<=7;i++){const u=t.slice(1).map((q,j)=>q-t[j]);signed[i]=u;t=u.map(Math.abs);}
const ties=Object.values(signed).flat().filter(x=>!x).length;
for(let b=0;b<2;b++)for(let k=0;k<2;k++){const spots=[...sites[b], [6,k]];
const neg=[],zero=[],tied=[];for(const [i,u] of Object.entries(signed))for(let j=0;j<u.length;j++){if(u[j]<0)neg.push(i+':'+j);if(u[j]===0)zero.push(i+':'+j);}
const marked=spots.map(x=>x.join(':'));
if(neg.some(x=>!marked.includes(x)))continue;
if(spots.some(([i,j])=>signed[i][j]>0))continue;
for(const z of marked)if(zero.includes(z))tied.push(z);
if(tied.length>2)continue;
for(let q=0;56*q<=rem;q++)for(let y=0;56*q+28*y<=rem;y++)for(let x=1;56*q+28*y+8*x<=rem;x++){const s=cap-rem+56*q+28*y+8*x;
const g=lift(lift(lift(a,q),y),x);
const z=ties+shallow+(q===0)+(y===0);
const key=b+':'+k+':'+tied.join('+');
take(g,s,key); if(z===1&&tied.length===1)take(g,s,'strict:'+key);
if(tied.length===1)take(g,s,'all:two');
}
}}
function rec(i,rem){if(i===5)return finish(rem);for(let x=0;x*w[i]<=rem;x++){a[i]=x;rec(i+1,rem-x*w[i]);}}
rec(0,cap);return win;
}
const w=run(301);
if(w["all:two"][0]!==48||w["all:two"][2]!==1||
   w["strict:0:1:4:0"][0]!==231||w["strict:0:1:4:0"][2]!==1||
   Object.keys(w).filter(k=>k.startsWith("strict:")).length!==1)
  throw Error("minimum certificate");
console.log(w);
```

These certificates separate a selected frozen sign label, an actual tie, and the wheel's endpoint information. They do not control the anchored prime-3 wall.