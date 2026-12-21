# Mod 13 breaks the two forced four-way seams and gives an exact relocation price

The fixed frame starts at 527 mod 1155 and ends at 622 mod 1155 after half-span 625. The [span-18 primitive analysis](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) uses the four alternatives
```
33534  35334  51534  53334
```
with incoming fourth-row edge (4,2,0,1), outgoing edge (4,1,1,1), and common label 01111. The [forced-span census](https://github.com/eliottcassidy2000/math/blob/7b867b3e32cc051f8dd6e7e938a3f78fe770a000/research/lagrange-gilbreath-wheel1155-optimal-primitive-skeleton-forced-spans.md) requires both starts 277 and 382 in every cutoff-18 optimum. We keep the same four literal paths and mark, add 13 to the sieve, and ask what survives in this frame.

## Three distinct costs

1. **Endpoint obstruction without any gap cap.** The union of positions used by the four paths, relative to the start, is U={0,3,5,6,8,11,14,18} in half-span. For starts 277 and 382 the requirement that all these positions survive picks exactly one root phase mod 13: 11. But the terminal physical position is root+1250, which is 0 mod 13 in that phase. Moving only the terminal point does not repair the marked pair: the second window in phase 11 also has no legal incoming collar.
2. **The whole frame needs cap seven**, even without imposing any four-way window. Here cap means maximum half-gap; the original cap was five. A plain bridge is possible exactly when all consecutive survivors between its pinned endpoints are separated by at most the cap. Taking every survivor proves sufficiency; skipping them cannot improve the largest gap.
3. **Keeping two marked windows needs cap eight and a relocation.** The only surviving pair of marked four-way starts in an endpoint-admissible phase is (172,382): move the original first one left by exactly 105, keep the second. At root phase 9 its exact cap is 8, and at root phase 12 it is 9. These are also sufficient: take all survivors between the forced collars and windows, then substitute any of the 16 pairs of alternative paths. Each insertion leaves both the physical position and the full fourth-row edge unchanged. This gives 16 words with identical fourth row, pinned span, and fixed endpoints. At cap seven at most one of the marked four-way pieces can be inserted.

The endpoint test and the actual four-row collar test are distinct. For example, phases 10 and 4 have 4 and 2 locally surviving alternatives at 277 and 382 respectively, but their second and first incoming collars respectively are impossible.

## Exact marked census

For the mark (4,2,0,1), any preceding four gaps end in 4. The previous gap is 2 or 6, and the one before that differs by 2 from it and is positive. Its predecessor differs from it by 1 or 3. Thus the preceding three gaps are bounded by 11, 8, 6 respectively regardless of any imposed cap. The replay checks this small candidate set and finds the only legal collar at any surviving four-way site in the frame is 5424. So there is no extrapolation from a bounded search on the collar. For each phase and possible pair, the maximum of all forced gaps and the unavoidable bridge gaps gives its exact price.

| Root mod 13 | Bare frame cap | Marked four-way starts | Two-window cap |
|---:|---:|:---|---:|
| 0 | impossible | 172 | impossible |
| 1 | 7 | 277 | impossible |
| 2 | 8 | none | impossible |
| 3 | 8 | 172 | impossible |
| 4 | 7 | none | impossible |
| 5 | 7 | 382 | impossible |
| 6 | 9 | none | impossible |
| 7 | 7 | 277 | impossible |
| 8 | 7 | 382 | impossible |
| 9 | 8 | 172,382 | 8 |
| 10 | 7 | 277 | impossible |
| 11 | impossible | 277 | impossible |
| 12 | 9 | 172,382 | 9 |

This is a sharpened local-to-global obstruction for one finite wheel model. It neither computes a new global fourth-row maximum over arbitrary gadgets nor asserts any prime realization.

```js
const primes=[3,5,7,11,13],U=[0,3,5,6,8,11,14,18],W=['33534','35334','51534','53334'];
function update(E,g){let x=g,v=[g];for(let y of E)v.push(x=Math.abs(x-y));return v;}
function edge(G){return G.reduce(update,[]).join();}
const collars=[];for(let a=1;a<=11;a++)for(let b=1;b<=8;b++)for(let c=1;c<=6;c++)if(edge([a,b,c,4])==='4,2,0,1')collars.push([a,b,c,4]);
const table=[];
for(let a=0;a<13;a++){
 const root=527+1155*a,ok=i=>primes.every(p=>(root+2*i)%p);
 const bridge=(l,h)=>{if(l>h||!ok(l)||!ok(h))return Infinity;let m=0,j=l;for(let i=l+1;i<=h;i++)if(ok(i)){m=Math.max(m,i-j);j=i;}return m;};
 const valid=(s,G)=>{let i=s;if(!ok(s))return false;for(const g of G)if(!ok(i+=g))return false;return true;};
 const entries=[];
 for(let s=0;s+18<=625;s++)if(U.every(u=>ok(s+u)))for(const G of collars){const begin=s-G.reduce((x,y)=>x+y,0);if(begin>=0&&valid(begin,G))entries.push({s,begin,G});}
 let double=Infinity;
 for(let x of entries)for(let y of entries)if(x.s+18<=y.begin){let cap=Math.max(5,...x.G,...y.G,bridge(0,x.begin),bridge(x.s+18,y.begin),bridge(y.s+18,625));double=Math.min(double,cap);}
 table.push([root%13,bridge(0,625),entries.map(x=>x.s),double,[277,382].map(s=>W.filter(w=>valid(s,[...w].map(Number))).length)]);
}
console.log(table);
if(JSON.stringify(table.map(([r,c,s,d])=>[r,c,s,d]))!==JSON.stringify([[7,7,[277],Infinity],[5,7,[382],Infinity],[3,8,[172],Infinity],[1,7,[277],Infinity],[12,9,[172,382],9],[10,7,[277],Infinity],[8,7,[382],Infinity],[6,9,[],Infinity],[4,7,[],Infinity],[2,8,[],Infinity],[0,Infinity,[172],Infinity],[11,Infinity,[277],Infinity],[9,8,[172,382],8]]))throw Error('phase table');
for(const w of W){let E=[4,2,0,1],s='';for(const g of w){E=update(E,+g);s+=E.pop();}if(s!=='01111'||E.join()!=='4,1,1,1')throw Error(w);}
```
