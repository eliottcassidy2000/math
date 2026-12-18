# Two integer boundary heights still do not repair the mandatory product pair

Use the large-factor end as the physical left end, and let H_j be the unsigned integer difference height there. The [first actual-prime collision](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/research/ramanujan-gilbreath-unsigned-first-height-mandatory-products-on-actual-primes.md) kept H_1 but not H_0. Both can be held simultaneously, at the same sharp width.

**Unconditional witness.** The following windows each contain 29 consecutive primes (28 half-gaps).
```
30169081 .. 30169457:
5,9,12,4,24,11,1,14,3,6,4,11,1,5,1,5,10,5,4,5,4,20,1,8,1,5,7,2
86858017 .. 86858533:
5,1,5,4,32,1,3,14,6,6,1,5,9,21,4,6,2,1,2,12,21,9,21,7,32,3,19,6

P_2 = 119039658110650871193600000
P_4 = 347849518888331911574323200
left edges begin (5,4,1,4,3,1,0,2) and (5,4,0,3,21,21,19,17).
```
The products and both H_0=5,H_1=4 coincide. H_2 is 1 versus 0. Trial division on every integer in each interval independently recovers these full prime lists; the products use the parity of the half-gap in the reversed factor order. Width 28 is sharp because the preceding exact valuation census rules out the same product pair with H_1 at all shorter widths.

At width 28, the known valuation relation changes the third gap's parity and preserves the first two. H_2 parity is the XOR of the first and third gap parities, so **every** realization of this relation changes H_2 parity, regardless of integer lifts. The scan grouped all eligible opposite words through 150,000,000 by shared outside mask and marked data. It reproduced the earlier witness, and registered seven arrivals joining an opposite window with the same (H_0,H_1), none also of the same span. Its counts are arrivals with an earlier opposite word, not counts of unordered pairs. As a separate bounded check, the specific [guarded width-47 relation](https://github.com/eliottcassidy2000/math/blob/163c7030bf2d9ef39340eb98d432c61ef57bff61/research/gilbreath-guarded-products-two-ended-stop-and-terminal-height.md) had no outside-mask match at all in this range. This is not a census of all width-47 guarded relations.

**Same span is possible under Dickson.** Prescribe the first three half-gaps (1,2,10) on the even-third side and (1,2,1) on the odd-third side. These respect the required relation (take physical first bit odd, second even on both); their first heights are (1,1) and H_2 is 7 versus 0. The union of the initial prime offsets {0,2,6,8,26} misses a residue modulo every prime: directly for 2,3,5 and by size thereafter. For later offsets require every cumulative half-gap to be 0 modulo the product of odd primes up to 29, or any larger prescribed wheel. Enforce the cumulative parity prescribed by each full mask, using CRT, and take the offsets increasing. Choose the same final cumulative half-gap on both sides, possible since both masks have equal weight. This adds only residue zero to the small-prime offset sets; primes above the wheel see fewer offsets than residues.

For each word separately, force every unmarked integer between its endpoints composite by imposing a unique auxiliary prime greater than the common span on that offset. These congruences do not obstruct the marked forms, since their offset differences are strictly smaller than each such prime. Include a compatible common start class on the prescribed wheel. Dickson's prime-tuples conjecture applied to the resulting linear forms then gives consecutive-prime realizations of each word with the same span and the same marked H_0,H_1. This construction is unconditional as a wheel-admissible pair, conditional as a prime statement. Neither part concerns a failure of the leading Gilbreath wall at 2.

## Scan replay (JavaScript)

```js
const run=(L)=>{const z=new Uint8Array((L>>1)+1);z[0]=1;for(let p=3;p*p<=L;p+=2)if(!z[p>>1])for(let j=(p*p)>>1;j<z.length;j+=p)z[j]=1;
const configs=[[28,[3,8,12,13,19],[4,6,7,17,25]],[47,[17,19,43],[14,31,32]]].map(([m,A,B])=>{let pair=s=>[s.filter(j=>j<32).reduce((x,y)=>(x|1<<y)>>>0,0),s.filter(j=>j>=32).reduce((x,y)=>(x|1<<(y-32))>>>0,0)];let a=pair(A),b=pair(B);return {m,a,b,f:a.map((v,i)=>(v|b[i])>>>0),banks:Array.from({length:4},()=>new Map()),cnt:[0,0],ans:[null,null,null,null],matches:[0,0,0,0],equal:[0,0,0,0]};});
let prev=3,w=0,u=0,n=0,t=new Int32Array(64),pg=new Int32Array(64);
for(let p=5;p<=L;p+=2)if(!z[p>>1]){let h=(p-prev)/2;pg[n&63]=prev;t[n&63]=h;prev=p;u=((u<<1)|(w>>>31))&32767;w=((w<<1)|(h&1))>>>0;n++;
for(const c of configs){if(n<c.m)continue;let w1=c.m===28?(w&268435455):w,u1=c.m===28?0:u;
 const v0=(w1&c.f[0])>>>0,v1=(u1&c.f[1])>>>0;const side=v0===c.a[0]&&v1===c.a[1]?0:v0===c.b[0]&&v1===c.b[1]?1:-1;if(side<0)continue;c.cnt[side]++;
 const q=(n-c.m)&63,lo=pg[q],d0=t[q],d1=Math.abs(t[(q+1)&63]-d0),d2=Math.abs(Math.abs(t[(q+2)&63]-t[(q+1)&63])-d1);
 const key=`${(w1&~c.f[0])>>>0}:${(u1&~c.f[1])>>>0}`,keys=[key,`${key},${d1}`,`${key},${d1},${d0}`,`${key},${d1},${d0},${p-lo}`];
 let vals=[lo,p,d0,d1,d2,w1,u1];for(let i=0;i<4;i++){let g=c.banks[i].get(keys[i]);if(!g)c.banks[i].set(keys[i],g=[new Map(),new Map()]);
 let other=g[1-side], diff=[...other.entries()].find(x=>x[0]!==d2);if(other.size)c.matches[i]++;if(other.has(d2))c.equal[i]++;if(!c.ans[i]&&diff)c.ans[i]=[diff[1],vals];
 if(!g[side].has(d2))g[side].set(d2,vals);}
}}return{L,n,configs:configs.map(({banks,...c})=>c)}}
const R=run(150000000);
if(R.n!==8444394 || R.configs[0].cnt.join()!=="7920,7572" ||
 R.configs[0].matches.join()!=="238,28,7,0" ||
 R.configs[1].cnt.join()!=="122109,124535" ||
 R.configs[1].matches.some(Boolean)) throw Error("census");
if(R.configs[0].ans[2].map(t=>t[0]).join()!=="30169081,86858017")throw Error("witness");
console.log(JSON.stringify(R));
```
