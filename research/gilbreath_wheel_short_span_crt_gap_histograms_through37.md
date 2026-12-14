# Recover the gap histogram through prime 37 from one scan of the wheel through 23

All distances below are in **half-coordinates** (twice these numbers is the physical prime gap). Instead of making 29, 29·31, or 29·31·37 copies of the old wheel, count its short windows and give each window an exact CRT weight.

| Largest prime | Largest half-gap | Count of largest gaps per period |
|---|---:|---:|
| 29 | 23 | 2 |
| 31 | 29 | 2 |
| 37 | 33 | 24 |

The first two maxima are already implicit in the [wheel-through-29](https://github.com/eliottcassidy2000/math/commit/03b5c043f96ae48c5d5b7cee1bb24f986b04d87c) and [wheel-through-31 bridge papers](https://github.com/eliottcassidy2000/math/commit/879eab7ea4fafe8b9659aff66a80e7609e421c22). Here the gain is the full histogram and a reusable aggregate rule; the field of view goes through 37 without instantiating any of the new wheel units. This is a wheel calculation, not the distribution of actual prime gaps.

## Aggregate refinement when the spans are short

Let M_j be the maximum sum of j consecutive old gaps. Add r distinct primes coprime to the old wheel period, all strictly greater than M_r. Every new gap spans at most r+1 old gaps: if it swallowed r+1 old sites, the first r+1 consecutive interior sites would have span at most M_r, so no new prime could delete two of them. Conversely every old window of r+1 gaps lifts to a new gap. Assign its r interior sites bijectively to the new primes. All assigned residues differ from the endpoint residues at their respective primes, again by M_r, and the CRT gives the lift.

More generally for an old k-gap window (k ≤ r+1) of total span s, all interior residues are distinct at each new prime and none collides with an endpoint. Only the two endpoints can coincide. If j prescribed interior sites are required to survive, each new prime q has exactly q−2+1(q divides s)−j admissible phase choices. Inclusion–exclusion on the k−1 unwanted interior survivors gives the exact weight

```
sum_{j=0}^{k-1} (-1)^j binom(k-1,j) product_q (q-2+1(q divides s)-j).
```

Thus no detailed local shape is needed beyond (k,s) in this regime. The old wheel through 23 has M_1…M_5 = 20,23,29,33,36. This proves the 29 and 31 histograms directly.

## The first collision at 37 has a signed correction

For the batch {29,31,37}, the strict span criterion fails at M_3=29. No new gap can swallow five old sites: five consecutive old sites have span at most 33, so no added prime deletes three, and a two-site deletion by 31 or 37 can only use the two extreme sites, because any shorter subspan is at most 29. Covering five distinct sites would then require a disjoint 29-pair among the middle three, whose span is at most 23. This is impossible.

- For up to three old gaps the aggregate weight works unchanged.
- In a four-gap window, the three internal sites are distinct at all three primes. Each assignment of them to distinct primes counts once, except that 29 cannot take a site whose distance to an endpoint is 29. Each such collision removes two assignments. The old scan finds two endpoint incidences, both at total half-span 30.
- In a five-gap window, the only way to swallow four sites is if the outer two internal sites are 29 apart, consuming 29 together; the middle sites go to 31 and 37 in either order. Their distances to the endpoints are at most 29. The paired sites also cannot collide with an endpoint at 29: the short distances are at most 20 and the cross-distances are strictly between 29 and 58. There is exactly one such old window, at total half-span 31.

So the exact correction to a no-collision four-window calculation is **−4 at half-gap 30 and +2 at half-gap 31**, with neither an independence assumption nor a huge-period scan. At the half-gaps 29 through 33 the resulting counts are 1654, 452, 26, 48, 24.

The [Holt–Rudd wheel-closure recurrence](https://arxiv.org/abs/1402.1970) supplies the primary comparison for merging old gaps. Their recurrence motivates retaining closure multiplicities; the calculation here uses inclusion–exclusion with shared endpoint phases. The [older least-residue simplex calculation](https://github.com/eliottcassidy2000/math/commit/db40fb28f653008c5ae7e92d72dc0b2c34f0f25c) is a separate prompt for testing a quotient against its marked boundary, not evidence for the wheel formula.

## Exact replay for the collision batch

```js
function scan37(){
const P=[3,5,7,11,13,17,19,23],Q=P.reduce((a,b)=>a*b,1),q=15015;
const old=Array.from({length:q},(_,i)=>i).filter(x=>P.slice(0,5).every(p=>x%p));
const H=Array.from({length:6},()=>Array(90).fill(0)),Bad=Array(90).fill(0),Extra=Array(90).fill(0),buf=[],prefix=[];
let n=0,prev=1;
function put(d,save,skip){
  buf.push(d);if(buf.length>5)buf.shift();
  if(save){n++;if(prefix.length<4)prefix.push(d);}
  let s=0;
  for(let k=1;k<=buf.length;k++){
    s+=buf[buf.length-k];if(k<=skip)continue;
    H[k][s]++;
    if(k===4){const a=buf.length-4;Bad[s]+=Number(s-buf[a]===29)+Number(s-buf.at(-1)===29);}
    if(k===5&&s-buf[0]-buf[4]===29)Extra[s]++;
  }
}
for(let i=0;i<Q;i+=q)for(const j of old){
 const x=i+j;if(x<=1||!(x%17&&x%19&&x%23))continue;put(x-prev,true,0);prev=x;
}
put(Q+1-prev,true,0);prefix.forEach((d,i)=>put(d,false,i+1));
if(n!==36495360||H[3].findLastIndex(Boolean)!==29||H[2].findLastIndex(Boolean)!==23)throw Error("base");
function bin(n,k){let c=1;for(let j=1;j<=k;j++)c=c*(n+1-j)/j;return c;}
const G=Array(90).fill(0),ps=[29,31,37];for(let k=1;k<=4;k++)for(let s=1;s<90;s++)if(H[k][s]){
 let c=0;for(let j=0;j<k;j++)c+=(-1)**j*bin(k-1,j)*ps.reduce((v,p)=>v*(p-2+Number(s%p===0)-j),1);
 G[s]+=H[k][s]*c;
}
for(let s=0;s<90;s++)G[s]+=2*(Extra[s]-Bad[s]);
if(G.reduce((a,b)=>a+b)!==n*28*30*36||G.reduce((a,b,i)=>a+b*i,0)!==Q*29*31*37)throw Error("total");
return {G,baseMax:H.map(h=>h.findLastIndex(Boolean)),bad:Bad.flatMap((x,i)=>x?[[i,x]]:[]),extra:Extra.flatMap((x,i)=>x?[[i,x]]:[])};
}
const x=scan37();
if(String(x.G.slice(29,34))!=="1654,452,26,48,24"||x.G.findLastIndex(Boolean)!==33||
   JSON.stringify(x.bad)!=="[[30,2]]"||JSON.stringify(x.extra)!=="[[31,1]]")throw Error("spectrum");
console.log(x);
```
