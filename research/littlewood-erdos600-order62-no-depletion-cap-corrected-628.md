# Corrected order-62 large-fiber maximum without depletion: 628

The earlier [no-depletion replay](https://github.com/eliottcassidy2000/math/blob/ec4971c285753cd82370785bcb4f9b24c42622cd/research/erdos600-order62-large-fibers-without-depletion-exact-627.md) cached page type `233` at 17; the exact score is **18**. With this correction its scoped maximum rises from 627 to **628**: a 62-vertex single-page Schläfli lift, every fiber at least two, and at least one fiber of size six or more. This is below the known 648 construction and is not a result for other hosts or cross-page edges.

**The local correction.** Put all 12 edges from the part of size two to the other two parts, and put a 6-cycle between the two parts of size three (delete a perfect matching from their complete bipartite board). All 18 edges belong to exactly two triangles. For the upper bound, a score of at least 19 would require at least seven edges on the 3×3 board, since at most 12 edges touch the size-two part. Then neither vertex of that part can use all six incident edges: its link would be the full board, with at least one degree exceeding two. Total incidence is at most ten, so to reach 19 the board must actually be complete and both link vertices must have degree five. But a degree-five link there selects parts of sizes two and three and induces a degree-three vertex. This is impossible. The older size-five proof already scores 233 correctly via its separate bonus; the error is specifically the cached value in the no-depletion replay.

| Largest fiber | Profiles with a largest fiber at line 0 | Correct maximum |
|---:|---:|---:|
| 6 | 23751 | **628** |
| 7 | 3276 | 618 |
| 8 | 351 | 610 |
| 9 | 26 | 595 |
| 10 | 1 | 580 |

One winner has size six at line 0, size three at lines **14, 15, 16, 17**, and size two elsewhere. Its page histogram is 26·222 + 11·223 + 2·226 + 3·233 + 3·236. All 160 winning profiles with a largest fiber pinned at 0 have this histogram. The explicit graph check counts **104 edges in one triangle and 524 in two**.

## Replay

Define `local` and `schlafli` using the [pinned exact page compiler](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md), then run:

```js
const O=[];const output=x=>O.push(x);
const {tri}=schlafli();
const old={"222":12,"223":14,"224":16,"225":17,"233":18,"234":20,"235":22,"244":24,"245":26,"255":30,"333":21,"334":25,"335":28,"344":30,"345":32,"444":36};
const cache=new Map;
function lookup(i,j,k){const a=[i,j,k].sort((x,y)=>x-y),s=a.join(",");if(!cache.has(s))cache.set(s,old[a.join("")]??local(...a).best);return cache.get(s);}
for(let b=6;b<=10;b++){
 const v=Array(27).fill(2);v[0]=b;let best=0,ways=0,tested=0,witness=null,hist=null;
 function f(i,k){if(i===27||k===0){if(k)return;tested++;let total=0,H={};for(let t of tri){const a=t.map(z=>v[z]).sort((x,y)=>x-y);total+=lookup(...a);H[a.join("")]=(H[a.join("")]??0)+1;}if(total>best){best=total;ways=1;witness=v.slice();hist=H;}else if(total===best)ways++;return;}
 for(let q=0;q<=Math.min(k,b-2);q++){v[i]=2+q;f(i+1,k-q);v[i]=2;}
 }
 f(1,10-b);output({b,best,ways,tested,witness,hist});
}
if(O.map(x=>x.best).join()!=="628,618,610,595,580"||O[0].ways!==160)throw Error("maxima");
for(const [k,v] of Object.entries(old))if(local(...[...k].map(Number)).best!==v)throw Error("small page "+k);
function replay(sz){
 const {tri}=schlafli();let n=0;
 const pos=sz.map(e=>{const a=n;n+=e;return a;}),A=Array.from({length:n},()=>new Uint8Array(n));
 const W=new Map(),H={};
 function add(i,j){if(A[i][j])throw Error("duplicate");A[i][j]=A[j][i]=1;}
 for(const t of tri){
  const [i,j,k]=t.slice().sort((a,b)=>sz[a]-sz[b]),[a,b,c]=[i,j,k].map(u=>sz[u]);
  const s=[a,b,c].join(",");H[s]=(H[s]??0)+1;if(!a)continue;
  if(!W.has(s))W.set(s,local(a,b,c).W);
  const {row,seq}=W.get(s);
  for(let u=0;u<a;u++)for(let v=0;v<b;v++)if(row[u]>>v&1)add(pos[i]+u,pos[j]+v);
  for(let v=0;v<seq.length;v++){const [x,y]=seq[v];
   for(let u=0;u<a;u++)if(x>>u&1)add(pos[i]+u,pos[k]+v);
   for(let u=0;u<b;u++)if(y>>u&1)add(pos[j]+u,pos[k]+v);
  }
 }
 const cnt=[0,0,0];if(n!==62)throw Error("order");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){
  let d=0;for(let k=0;k<n;k++)d+=A[i][k]&A[j][k];
  if(d!==1&&d!==2)throw Error("triangle cap");cnt[d]++;
 }
 return {cnt:cnt.slice(1),H};
}
const W=[6,2,2,2,2,2,2,2,2,2,2,2,2,2,3,3,3,3,2,2,2,2,2,2,2,2,2], result=replay(W);
if(result.cnt.join()!=="104,524")throw Error(result);
```
