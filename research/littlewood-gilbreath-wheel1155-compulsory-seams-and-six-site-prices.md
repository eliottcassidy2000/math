# Compulsory physical seams in the wheel-1155 fourth-row compiler

**Finite-exact.** Frame 527→622 with advancing half-gap span 625, raw alphabet 1 through 5, depth-four observations, and all constraints and warm starts as in the [full price ladder](https://github.com/eliottcassidy2000/math/blob/5b5af2de68a80dd9ca4dc01191fc000e83f9b6c0/research/euler-gilbreath-wheel1155-all-local-span-costs.md). All intervals below are measured in half-gap coordinates from 527. The new observable is the intersection of physical primitive-tile intervals over **every** maximizing marked packing, not just an interval seen in one maximizing witness. These are counts of intervals, not counts of distinct observations or paths.

| Cutoff | Maximum | All maximizing raw lengths | Compulsory intervals | Intervals occurring in some optimum | Number of four-way tiles in every optimum |
|---:|---:|---:|---:|---:|---:|
| 12 | 32768 | 165–227 | 10 | 22 | 0 |
| 18 | 84934656 | 173–211 | 12 | 32 | 2 |
| 21 | 150994944 | 173–208 | 13 | 31 | 4 |
| 28 | 226492416 | 173–204 | 14 | 30 | 4 |
| 38 | 226492416 | 173–204 | 13 | 32 | 4 |
| 39 | 339738624 | 173–200 | 14 | 31 | 4 |

The cutoff-18 row independently agrees with the [forced-skeleton census](https://github.com/eliottcassidy2000/math/blob/7b867b3e32cc051f8dd6e7e938a3f78fe770a000/research/lagrange-gilbreath-wheel1155-optimal-primitive-skeleton-forced-spans.md). The [span-30 cross-check](https://github.com/eliottcassidy2000/abstract-structures/blob/fe5a9ce49bd930b8f429fb1bf6a15c2a7eaf5164/concepts/marked-path-jet-comparison/gilbreath-wheel1155-primitive-span30-jumps.md) independently validates the cutoff-28 maximum. The [span-18 primitive census](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) and [span-21 arithmetic shift](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md) give examples of optimal packings. Here the four quaternaries at 277–295, 382–400, 235–256 and 340–361 are all compulsory by cutoff 21 and remain so at 39. In fact there is no primitive tile with more than four alternatives anywhere in this frame through span 39. The last two price increases come from specific three-way tiles, not larger arity: 492–520 at cutoff 28 and 112–151 at cutoff 39, each compulsory when it first appears and at 39. At cutoff 39 the 14 compulsory intervals are:
```
112..151 172..187 187..205 217..232 235..256 277..295 340..361 382..400 403..415 427..445 445..460 492..520 592..610 613..625
```
At cutoff 38 the short interval 112–130 is no longer compulsory, despite no change in the optimum or its length set from cutoff 28. It is restored neither as a tile nor as a compulsory interval at 39: the longer 112–151 is compulsory instead.

## Deleting one physical interval

Exclude all **primitive tiles** with that exact physical interval, keeping ordinary moves and other marked primitive tiles. This is a local repair experiment on the compiler, not an exclusion of all paths crossing that physical location.

| Forbidden interval at cutoff 39 | New maximum | Fraction retained |
|---|---:|---:|
| 112–151 | 226492416 | 2/3 |
| 235–256 | 254803968 | 3/4 |
| 340–361 | 254803968 | 3/4 |
| 492–520 | 226492416 | 2/3 |

The two 21-wide bans thus permit a better replacement than simply losing a factor four: both recover exactly a ternary share. This equality of repair prices is for two separate single deletions, not a product assertion for joint deletions.

## Why the tied-path computation is exact

A mark is the observation index, the physical half-gap span, and the full incoming difference register including wheel phase. Once every member of a fixed-label, fixed-endpoint fiber has a common interior mark, its pieces form an actual Cartesian product: each legal prefix at that mark may concatenate with each legal suffix, and the equal output word breaks at the same index. Conversely every path in the fiber gives one such pair. Cutting at all common marks leaves primitive factors: if a factor had an internal common mark it would be common to the whole fiber by the product property. Products from different tiles refer to pieces of one marked path, not a sum over different output words. Consequently each optimal primitive packing is represented in the DAG of primitive tiles and ordinary moves, and any such DAG path gives a legal packing. On a tie at a state keep intersection of forced intervals, union of possible intervals, and union of raw lengths/four-way counts; appending a tile adds its interval to both sets. Lower scores can never overtake a larger score after the same marked state. This is the arithmetic tensor distinction between exact Cartesian splitting and max-selection across incompatible placements.

## Replay

Use the [span-18 replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) through the construction of the list P, replacing the search limit 18 by 39 in the line containing `u+y<=18`. Stop before `function run(K)`. Then append:
```js
const ints=[...new Set(P.map(a=>a.from+".."+a.to))].sort((a,b)=>parseInt(a)-parseInt(b)||a.localeCompare(b));
const bits=new Map(ints.map((x,i)=>[x,1n<<BigInt(i)]));
const idx=new Map(S.map((x,i)=>[x.join(),i]));
function run2(K,omit=[]){
 const D=Array.from({length:626},()=>new Map),G=new Map;
 for(let x of P){if(omit.includes(x.from+".."+x.to))continue;let i=idx.get(x.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(x);}
 const add=(m,j,v,L,force,allow,mix)=>{
   let w=m.get(j);if(!w||v>w.v)m.set(j,{v,L,force,allow,mix:new Set(mix)});
   else if(v===w.v){w.L|=L;w.force&=force;w.allow|=allow;for(let x of mix)w.mix.add(x);}
 };
 function init(p,E,s,k){
   if(k===4){add(D[s],idx.get([p,...E].join()),1n,16n,0n,0n,[0]);return;}
   for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 for(let s=0;s<625;s++)for(let [i,o] of D[s]){
  function put(j,u,len,c,bit){if(s+u>625)return;add(D[s+u],j,o.v*BigInt(c),o.L<<BigInt(len),o.force|bit,o.allow|bit,c===4?[...o.mix].map(x=>x+1):o.mix);}
  for(let a of T[i])for(let j of a)put(j,S[j][1],1,1,0n);
  for(let a of G.get(i)||[])if(a.to-a.from<=K)put(idx.get(a.end.join()),a.to-a.from,a.paths[0].length,a.paths.length,bits.get(a.from+".."+a.to));
 }
 const ans=new Map;
 for(let o of D[625].values())add(ans,0,o.v,o.L,o.force,o.allow,o.mix);
 let o=ans.get(0),read=b=>ints.filter(x=>b&bits.get(x));
 let lens=[];for(let n=0,L=o.L;L;L>>=1n,n++)if(L&1n)lens.push(n);
 return {K,v:o.v.toString(),forced:read(o.force),allowed:read(o.allow),quad:[...o.mix].sort(),lens};
}
if(P.some(x=>x.paths.length>4))throw Error("arity");
for(let rec of [[12,"32768",165,227,63,10,22,0],[18,"84934656",173,211,39,12,32,2],[21,"150994944",173,208,36,13,31,4],[28,"226492416",173,204,32,14,30,4],[38,"226492416",173,204,32,13,32,4],[39,"339738624",173,200,28,14,31,4]]){
 const o=run2(rec[0]);
 let got=[o.K,o.v,o.lens[0],o.lens.at(-1),o.lens.length,o.forced.length,o.allowed.length,o.quad[0]];
 if(got.join()!==rec.join()||o.quad.length!==1)throw Error("optimum "+o.K);
}
if(run2(39).forced.join()!=="112..151,172..187,187..205,217..232,235..256,277..295,340..361,382..400,403..415,427..445,445..460,492..520,592..610,613..625")throw Error("forced");
for(let [x,c] of [["112..151","226492416"],["235..256","254803968"],["340..361","254803968"],["492..520","226492416"]])if(run2(39,[x]).v!==c)throw Error("deletion "+x);
```

## All 64 exact price fibers at cutoff 39

Extend the [cutoff-18 variable price experiment](https://github.com/eliottcassidy2000/math/blob/82f315a88f50e0e0592ba32e201ef04a7dea7ab3/research/heraclitus-gilbreath-wheel1155-quaternary-price-phase-diagram.md). Replace the weight of every primitive tile at each of the six named physical intervals by an arbitrary nonnegative variable `x_i` (zero bans it). The cutoff-39 price is exactly
```
31,850,496 * product_i max(1, x_i / t_i).
```
The interval order and thresholds are:
```
interval   277–295  382–400  235–256  340–361  492–520  112–151
t_i              2        3        3        3        2        2
```
This prices the two old four-way cells asymmetrically, despite their identical literal alternatives and identical cutoff-18 threshold 3. At cutoff 39, forbidding 277–295 alone retains half, but forbidding 382–400 alone retains three quarters. The split is a change in packing competition, not a change in the literal local fiber. The independence claim holds for **all 64 specified presence/absence patterns**, not merely one deletion or the actual prices. If a score ties at a threshold one may choose either presence or absence independently for that site. This does not say all maximizing raw-gap lengths are unchanged under repricing.

To verify the factorization, propagate a six-bit set of visited sites with each marked state. At a named interval set its bit and use neutral weight one, leaving all other weights unchanged. Half-gap span strictly increases, so each named interval may occur only once along one packing. The DP below computes best coefficient C[M] for **exact** mask M and checks C[M] = 31,850,496 / product_{i in M} t_i for all M. Then max over masks of C[M] times their selected prices factors coordinate by coordinate.

Append to the previous replay:
```js
const sites=["277..295","382..400","235..256","340..361","492..520","112..151"];
function price(K){
const D=Array.from({length:626},()=>new Map),G=new Map;
for(let x of P){let i=id.get(x.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(x);}
function init(p,E,s,k){
if(k===4){D[s].set(id.get([p,...E].join())*64,1n);return}
for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
}init(527,[],0,0);
for(let s=0;s<625;s++)for(let [z,v] of D[s]){
let i=z>>6,m=z%64;
function put(j,u,c,b){if(s+u>625)return;let k=j*64+(m|b),a=v*BigInt(c),d=D[s+u];if(a>(d.get(k)||0n))d.set(k,a);}
for(let a of T[i])for(let j of a)put(j,S[j][1],1,0);
for(let a of G.get(i)||[])if(a.to-a.from<=K){let q=sites.indexOf(a.from+".."+a.to);put(id.get(a.end.join()),a.to-a.from,q<0?a.paths.length:1,q<0?0:1<<q);}
}
let C=Array(64).fill(0n);for(let [z,v] of D[625])if(v>C[z%64])C[z%64]=v;
return C;
}
const C=price(39), q=[2n,3n,3n,3n,2n,2n];
for(let m=0;m<64;m++){
 let d=1n;
 for(let i=0;i<6;i++)if(m>>i&1)d*=q[i];
 if(C[m]*d!==31850496n)throw Error("price fiber "+m);
}
```

This calculation is for a finite wheel compiler only. The named tiles have not been certified as consecutive-prime windows. To turn a compulsory interval into a coarser prime-adjacency check one needs a separate residue or compositeness guard that eliminates all alternative routes at that interval, followed by a true-prime transfer.
