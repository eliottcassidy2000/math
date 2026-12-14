# Full length–retention frontier for the growing-wheel hot motif

Input: [Shannon's minimum-span wheel packing](https://github.com/eliottcassidy2000/math/commit/21d98c5b7705be329ef7731f11c98410db63d3d0), [Ramanujan's exact seam-tie break at minimum span](https://github.com/eliottcassidy2000/math/commit/5d505cbbc46f89507440d9761e58b5290ca272f0), and [the periodic hot-edge certificate](https://github.com/eliottcassidy2000/math/commit/41064a7943b95702327abe21c2e3a10fe48b330c). This is about the fixed 6,6 motif and positive seams divisible by 3, with the local tests of a finite wheel. It does not assert consecutive-prime realization.

**Results.** For any wheel through y≥11 the entire upper frontier for absolute untouched-seam density at fixed motif density has just slopes **2/3, 1/2, and 0**. No increase in motif density ever forces a loss in the *maximum absolute* untouched-seam density. The maximum untouched *fraction* is 2/3, but attaining it costs mean span Θ((log y)^9), compared with Θ((log y)^3) at minimum span. Attaining maximum *absolute density* can first be done at mean span Θ((log y)^6).

## Finite local bank and its exact global sum

On one fixed phase mod 3 the surviving heads live in translates, 105 apart, of B={0,15,21,30,36,45,51,66}. Within a block take a subset T of the surviving heads whose successive spacings are ≥15; record the point (n,e)=(|T|,number of spacings exactly 15). Across blocks the gap is at least 39, so neither conflicts nor untouched seams cross the block boundary. Each allowed local configuration is independent of the choices in other blocks.

Take the upper convex hull of the local (n,e) points. The exact 256-mask enumeration below shows that every slope belongs to {0,1/2,2/3,3/4}; every rightmost point also maximizes e. A 3/4 piece requires a four-head untouched run. There are exactly two such runs, one starting at 0 and the other at 21; either has an offset set exhausting 11, and therefore cannot occur on a wheel through 11. All other nonzero slopes can occur there. This eliminates any unsupported interpolation: a periodic wheel has a finite sum of local hulls, and arbitrary convex choices can be realized by repeating periods with chosen proportions. Hence the global upper hull is built by adding all segment lengths of the same slope, ordered from largest to smallest. The x-coordinate is number of motifs per full wheel period; the y-coordinate is untouched seams per period. Divide both by circumference for densities. To convert to mean span and untouched fraction use Q/n and e/n, respectively. Both arithmetic phases give the same aggregate hull by reflection. Mixing phases is not needed.

For the wheel through 11, Q=1155, the cumulative frontier vertices are
```
(0,0), (21,14), (33,20), (41,20).
```
Compare the earlier minimum-span range 7/41–20/41: this upper frontier recovers its upper endpoint and shows that no tape of any mean span can exceed 20/1155 untouched seams per unit physical length. One can still have 20 such seams per period at mean span 1155/33=35, and can attain a fraction 2/3 at mean span 1155/21=55. Through 13, the corresponding cumulative frontier vertices are (0,0),(93,62),(285,158),(437,158) with Q=15015; through 17 they are (0,0),(753,502),(3449,1850),(6331,1850) with Q=255255.

## Leading weights and the growing wheel cost

Let C_s be the average per 105-block of the horizontal length of pieces of slope s. For live mask S, each horizontal length is an integer function of S, so [Ramanujan's Boolean/CRT transform](https://github.com/eliottcassidy2000/math/commit/5d505cbbc46f89507440d9761e58b5290ca272f0) applies verbatim. In particular
```
C_(2/3) = 12 R({0,6,12,15,21,27,30,36,42}) + O((log y)^−10),
C_(1/2) = 12 R({0,6,12,15,21,27}) + O((log y)^−7),
C_0 = Θ((log y)^−3),
```
where R(F) is the product over 11≤p≤y of 1−|F mod p|/p.

For the first leading term, a slope-2/3 piece needs at least three heads with a 15-run: at least three heads to realize two untouched seams, and the slopes from the local table can only have that positive rate when such a run exists. There are four ordered consecutive 15-run triples in B. Each has nine offset sites and contributes a horizontal length three. Adding any fourth head adds at least one new site: the nine sites form two separate 6-spaced triples in one class mod 6, separated by a gap 18, and one triple in the other class; no new 6-spaced triple is already present. Thus the Möbius contribution at size nine comes just from these four triples. The same argument at the second leading term uses the six 15-pairs (six sites), each with a piece of length two; any third head adds a site. The number of selected heads at minimum span is Θ((log y)^−3), and the other two pieces have lower order, giving C_0. In both leading products all larger local factors are nonzero because the smallest prime tested is 11. Their sizes follow from the standard Mertens product with the convergent correction for a fixed offset pattern, as in the input notes.

Dividing the 105-block length by C_(2/3) gives the *shortest* mean span among tapes of maximum retention fraction 2/3. Dividing it by C_(2/3)+C_(1/2) gives the shortest mean span among tapes attaining maximum absolute untouched density. Both sharp frontiers come from real periodic selections at the breakpoints, not just support bounds. The odd-circumference parity argument of the linked input applies to these periodic selections as well; no finite upper gap cap is asserted.

## Compact replay

```js
const B=[0,15,21,30,36,45,51,66],A=[0,6,12];
const hull=[];
for(let m=0;m<256;m++){
 const E=new Map;
 for(let s=m;;s=(s-1)&m){
  const q=B.filter((_,i)=>(s>>i)&1),d=q.slice(1).map((x,j)=>x-q[j]);
  if(d.every(x=>x>=15)){const k=d.filter(x=>x===15).length;E.set(q.length,Math.max(E.get(q.length)??-1,k));}
  if(!s)break;
 }
 const Q=[...E.entries()].sort((a,b)=>a[0]-b[0]),H=[];
 for(const q of Q){
  while(H.length>=2){
   const [a,b]=H.slice(-2);
   if((b[1]-a[1])*(q[0]-b[0])>(q[1]-b[1])*(b[0]-a[0]))break;
   H.pop();
  }
  H.push(q);
 }
 if(H.at(-1)[1]!==Math.max(...E.values()))throw Error("max heads lose seams");
 const three=B.filter(x=>[x+15,x+30].every(y=>B.includes(y)));
 const four=three.filter(x=>B.includes(x+45));
 for(let j=1;j<H.length;j++){
  const [a,b]=H[j-1],[x,y]=H[j],u=(y-b)/(x-a);
  if(![0,1/2,2/3,3/4].includes(u))throw Error("slope");
  if(u===2/3&&!three.some(x=>[x,x+15,x+30].every(y=>m&(1<<B.indexOf(y)))))throw Error("missing triple");
  if(u===3/4&&!four.some(x=>[x,x+15,x+30,x+45].every(y=>m&(1<<B.indexOf(y)))))throw Error("missing quadruple");
 }
 hull.push(H);
}
function totals(P){
 let q=P.reduce((a,b)=>a*b,1), T=[0,0,0];
 for(let i=0;i<q;i++){
  let mask=0;for(let j=0;j<8;j++)if(A.every(a=>P.every(p=>(31+105*i+B[j]+a)%p!==0)))mask|=1<<j;
  const d=hull[mask];for(let j=1;j<d.length;j++){
   const [a,b]=d[j-1],[x,y]=d[j];const s=(y-b)/(x-a),k=[2/3,1/2,0].indexOf(s);
   if(k<0)throw Error("quadruple on 11-wheel");T[k]+=x-a;
  }
 }
 return T;
}
const z=[[11],[11,13],[11,13,17]].map(totals);
if(JSON.stringify(z)!=="[[21,12,8],[93,192,152],[753,2696,2882]]")throw Error("wheel");
```
