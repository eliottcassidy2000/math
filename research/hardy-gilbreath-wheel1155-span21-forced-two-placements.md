# The span-21 packing jump needs two specific placements

In the fixed wheel-1155 frame 527→622 of half-span 625, extend [Euler's primitive compiler](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) by decorating its max-product states with the set of used span-21 positions. [Riemann's independent computation](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md) gives the jump and an attaining packing. The new statement is universal across attaining primitive packings at every cutoff **21 through 24**: they use the span-21 blocks at **235–256 and 340–361**, and never the candidate at **445–466**.

All three candidate spans have the same four half-gap words:
```
335424  353424  515424  533424
```
At cutoff 24, forbid only the span-21 blocks at one marked placement at a time. Forbidding 235 or 340 lowers the optimum from 150,994,944 to **113,246,208**, exactly a factor 3/4 in either case. Forbidding 445 changes nothing. These are restrictions on primitive edges in the factorization; they do not ban every visit to that physical position or prove a claim about individual primes.

## Arithmetic locates all three candidate starts

The union of full-gap offsets of the four words, including start and end, is {0,6,10,12,16,22,30,34,42}. If (p=527+2s) is the physical starting integer, the admissible residues of (p) modulo 3, 5, 7 are respectively 1, 2, 3. Equivalently (p=52mod105) or (s=25mod105). Modulo 11 the allowed (p) residues are 4,7,8,9. The starts in this frame are exactly s=235,340,445. This is only the wheel calculation: the marked rows and packing restrictions explain why the third location never appears in an optimum. There are five available marked-state primitive instances across these three positions. For the preceding span-18 pattern the analogous physical class is (p=31mod105), which is (s=67mod105).

## Replay on Euler's pinned compiler

Use the definitions before `function run(K)` in the pinned Euler replay, raising the recursion span bound from 18 to 24. The additional primitive counts at spans 19 through 24 are 0,2,5,11,10,0. Append the code below. The extra tie mask uses bit `1 << j` to name a physical placement and bit `1 << subset` to record that subset as attainable. Physical positions strictly increase, so an edge never adds the same placement twice.
```js
const place=[235,340,445];
function marked(K,forbid=-1){
 const G=new Map;
 for(const g of P)if(g.to-g.from<=K&&!(g.from===forbid&&g.to-g.from===21)){
  const i=id.get(g.start.join());if(!G.has(i))G.set(i,[]);
  G.get(i).push(g);
 }
 const D=Array.from({length:626},()=>new Map);
 function init(p,E,s,k){
  if(k===4){D[s].set(id.get([p,...E].join()),[1n,1]);return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;
   let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }
 init(527,[],0,0);
 for(let s=0;s<625;s++)for(const [i,[v,mask]] of D[s]){
  function put(j,u,c,b){
   if(s+u>625)return;const a=v*BigInt(c),z=mask<<b,d=D[s+u].get(j);
   if(!d||a>d[0])D[s+u].set(j,[a,z]);else if(a===d[0])d[1]|=z;
  }
  for(const a of T[i])for(const j of a)put(j,S[j][1],1,0);
  for(const g of G.get(i)||[]){
   let b=0;
   if(g.to-g.from===21){const t=place.indexOf(g.from);if(t<0)throw Error(g.from);b=1<<t;}
   put(id.get(g.end.join()),g.to-g.from,g.paths.length,b);
  }
 }
 let V=0n,M=0;
 for(const [v,z] of D[625].values())if(v>V){V=v;M=z;}else if(v===V)M|=z;
 return [String(V),M];
}
for(let K=21;K<=24;K++)if(String(marked(K))!=="150994944,8")throw Error(K);
const q=place.map(s=>marked(24,s)[0]);
if(String(q)!=="113246208,113246208,150994944")throw Error(q);
```

Independent checks with the unsplit group menus give the same maxima and maximizing length sets through 24. A nonprimitive group may hide its span-21 factors; the universal placement assertion is about its exact primitive decomposition, not about whether an unsplit compiler labels those edges separately.
