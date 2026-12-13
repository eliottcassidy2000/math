# Every corner of the cap-twelve binary read is necessary

[The cap-twelve cutoff](https://github.com/eliottcassidy2000/math/blob/4b450d756d04e157ccdd85cde98afd227f72b594/research/gilbreath-cap-twelve-sharp-binary-cutoff.md) gives a binary apex at cut 68 using four normalized-gap parity bits. **All four reads are necessary for a fixed bank** which accepts every residue-admissible cap-twelve word of this length. If a read gives a prime's *mod-4 colour* instead of a gap parity, **all eight corner reads are necessary**, even allowing a fixed bank to read arbitrary other prime colours rather than corner colours.

## Four corners become eight

Write c_i=(p_i−1)/2 mod 2. With b_i the normalized-gap parity, b_i=c_i+c_(i+1)+1. Over F_2, Lucas gives
```
(1+S)^68 = (1+S^64)(1+S^4).
(1+S)^69 = (1+S^64)(1+S^4)(1+S).
```
The answer is the XOR of gap indices 0,4,64,68, or of prime-colour indices 0,1,4,5,64,65,68,69. This is a literal Cartesian cube of addresses (axis steps 1,4,64), not a new geometry on the prime line. The extra axis is the endpoint derivative that changes prime colours to gap parities. The four constant terms cancel.

## Ruling out smaller fixed banks

For each of 0,1,4,5, take the supplied half-gap word and move just the indexed prime label by −6. The resulting word remains raw-gap-cap twelve and misses a residue at every prime. Shifting all offsets by an odd constant makes every label odd; the arbitrary origin does not change any comparison or admissibility. Moving a single label by −6 flips just its mod-4 colour. The exact apex switches 1→0, 0→1, 1→0, and 0→1 in the listed order. Reflection gives witnesses at 69,68,65,64. So a fixed bank omitting even one of the eight primes cannot distinguish its designated pair, even if it reads every noncorner. For normalized-gap parity banks take the witnesses at 0 and 4 and their reflections: both moves are either a boundary move or also change a noncorner gap. For the interior move at 4 the adjacent gap 3 can change too, so **the four-corner formula by itself does not rule out a substitute noncorner gap read**. To rule out a bank of size three, use both prime moves at 4 and 5: their gap supports are {3,4} and {4,5}. Meeting both with one query forces 4; without 4 it takes two. At the left end, the move at 0 alters only gap 0. After reflection the same reasoning applies to 68 and the disjoint three-gap block {63,64,65}. Thus the minimum is four and the only minimum gap bank consists of the four corners.

This is a fixed-coordinate decision statement over the **congruence model**, not an adaptive lower bound, a statement about unrestricted gaps, or an unconditional existence theorem for actual prime blocks. The packets can be realized separately by consecutive primes conditional on Dickson, via the usual CRT deletion argument.

## Replay

```js
const witnesses=[[0,-6,"343335154663236364656121656433534326153346234365664545456162151563421"],[1,-6,"635153151513236364656121656433534326153346234365664545456162151563421"],[4,-6,"334635154663236364656121656433534326153346234365664545456162151563421"],[5,-6,"533463654663236364656121656433534326153346234365664545456162151563421"]];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67];
const J=[0,1,4,5,64,65,68,69];
const g=a=>a.slice(1).map((v,j)=>(v-a[j])/2-1);
const ok=a=>a.length===70&&g(a).every(x=>Number.isInteger(x)&&x>=0&&x<=5)
 &&P.every(p=>new Set(a.map(x=>((x%p)+p)%p)).size<p);
function apex(a){while(a.length>1)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));return a[0];}
const seen=new Set();
for(const [i,d,w] of witnesses){
  const a=[1];for(const x of w)a.push(a.at(-1)+2*Number(x));
  const b=[...a];b[i]+=d;
  for(const [u,v,j] of [[a,b,i],[a.map(x=>-x).reverse(),b.map(x=>-x).reverse(),69-i]]){
    if(!ok(u)||!ok(v)||u.some((x,k)=>((x-v[k])%4!==0)!==(k===j))
      ||apex(g(u))+apex(g(v))!==1)throw Error(j);
    seen.add(j);
  }
}
if(seen.size!==J.length||J.some(j=>!seen.has(j)))throw Error("corner coverage");
```