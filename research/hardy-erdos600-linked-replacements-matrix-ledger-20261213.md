# Erdős #600: a matrix page ledger for arbitrary linked replacements

Compare [Nemenyi's arbitrary independent stars](https://github.com/eliottcassidy2000/math/commit/f4f44ac95113e9fcb6351298d9ad712c87bba03f) with [Waller's linked donor clones](https://github.com/eliottcassidy2000/math/commit/942b8d63d42527a3a55f36590e44a418df530829). Linking the replacement vertices and freeing their individual neighborhoods can be handled in one marked matrix chart. They are different menus: the smaller sharp replacement radius at the Kneser benchmark uses arbitrary neighborhoods but does *not* need the link.

Let G have exactly one triangle on every old edge. Retire R and put Y=V−R. Let H be the binary adjacency matrix of the original graph on Y. Mark each old Y-edge as supported if its page survives in Y, orphaned otherwise. Choose a binary rectangle P with rows R and columns Y, and a symmetric zero-diagonal binary adjacency matrix J on R. Keep all the supported Y-edges, and keep an orphaned edge exactly when some row of P contains both endpoints. Do not add Y–Y edges. The following tests use **integer** products and only entries corresponding to specified edges:

- On a supported edge uv of Y, require (PᵀP)_(uv)≤1. On an orphaned edge, require (PᵀP)_(uv)≤2; it is absent if this is zero.
- On a spoke iv with P_(iv)=1, its pages are exactly (PH+JP)_(iv); require 1 or 2.
- On a replacement edge ij with J_(ij)=1, its pages are exactly (J²+PPᵀ)_(ij); require 1 or 2.

These conditions are necessary and sufficient in this menu. Indeed any old retained page is unaffected, and a repaired orphan has no Y-only page. The PH term can use the full *old* Y-board despite dropping uncovered orphans: at a specified spoke, any PH summand across an orphan is already covered by that same row. The other summands just mark the class of the third vertex in the block adjacency square. The gain is the number of ones in P plus |E(J)|, plus the number of covered orphans, minus three times the number of original triangles meeting R. Thus keeping both matrix orientations and the shared marks is essential; a row load alone is not a page count.

## Two replacements already gain on the 15-site Kneser graph

Write duads in KG(6,2) as ij. Replace the adjacent victims 12 and 34 with independent stars, keeping every orphan among the survivors that is recoverable by the chosen rows. Give them neighborhoods
```
12: {25,26,35,36,45,46}
34: {14,15,16,24,25,26}
```
The 30 supported Y-edges remain; the four orphaned edges 15–26, 16–25, 35–46, 36–45 are recovered. Twelve spokes now give **46 old-order edges**, with page histogram 26 at one and 20 at two. Nemenyi's one-victim bound of zero shows that two is the minimum replacement count for any positive gain in this marked menu. This does not say two replacements suffice to reach the global 51-edge optimum, or improve a deletion-radius claim for different edits.

The exact two-victim menu maxima are:

| Host | Original relation of the victims | Independent replacements | Linked replacements |
|---|---|---:|---:|
| KG(6,2), 45 old edges | Adjacent | 46 | 45 |
| KG(6,2), 45 old edges | Nonadjacent | 45 | 44 |
| 3×3 rook, 18 old edges | Adjacent | 21 | 20 |
| 3×3 rook, 18 old edges | Nonadjacent | 21 | 20 |

Each host is transitive on ordered pairs of each adjacency relation, so one representative suffices. For two replacements the shared-neighbor count must be 1 or 2 if linked. A row position with zero old internal degree must then be shared, and a position with internal degree two cannot be shared. Independently, the common row intersection cannot contain a supported Y-edge. These exact filters give the exhaustive two-row computation below.

```js
function run(){
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const K=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)K.push((1<<i)|(1<<j));
 function menu(G,R){
  const n=G.length, U=((1<<n)-1)^R;
  const V=G.map((_,i)=>i).filter(i=>U>>i&1),H=G.map(q=>q&U), O=H.map((m,i)=>V.reduce((z,j)=>z|((m>>j&1)&&!(H[i]&H[j])?1<<j:0),0));
  const original=G.reduce((s,q)=>s+pc(q),0)/2, supported=V.reduce((s,i)=>s+pc(H[i]&~O[i]),0)/2;
  const C=[];
  for(let S=U;;S=(S-1)&U){
    let z=0,d=0,can=true,orph=0;
    for(const i of V)if(S>>i&1){
      const h=pc(H[i]&S);if(h>2){can=false;break;}
      if(!h)z|=1<<i;if(h===2)d|=1<<i;
      orph+=pc(O[i]&S);
    }
    if(can&&pc(z)<=2)C.push({S,z,d,orph:orph/2,w:pc(S)});
    if(!S)break;
  }
  let best=[-Infinity,-Infinity],ways=[0,0],witness=[null,null];
  const bump=(mode,val,choice)=>{
   if(val>best[mode]){best[mode]=val;ways[mode]=0;witness[mode]=choice;}
   if(val===best[mode])ways[mode]++;
  };
  for(const a of C)for(const b of C){
   const i=a.S&b.S,nc=pc(i);
   const N=V.filter(v=>i>>v&1);let orph=0,good=true;
   for(const v of N){
    if(H[v]&i&~O[v]){good=false;break;}
    orph+=pc(O[v]&i);
   }
   if(!good)continue;
   const gain=supported-original+a.w+b.w+a.orph+b.orph-orph/2;
   if(!(a.z|b.z))bump(0,gain,[a.S,b.S]);
   if(nc>=1&&nc<=2&&!((a.z|b.z)&~i)&&!((a.d|b.d)&i))bump(1,gain+1,[a.S,b.S]);
  }
  return {best,ways,witness,candidates:C.length};
 }
 const G=K.map(a=>K.reduce((s,b,j)=>s|((a&b)?0:1<<j),0));
 const H=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>j!==i&&(i%3===j%3||Math.floor(i/3)===Math.floor(j/3))?1<<j:0).reduce((a,b)=>a|b,0));
 return [menu(G,1|(1<<K.indexOf(12))),menu(G,3),menu(H,3),menu(H,17)];
}
const r=run();
if(r.map(q=>q.best.join()).join(";")!=="1,0;0,-1;3,2;3,2"||
r.map(q=>q.ways.join()).join(";")!=="24,38;8,48;4,20;4,4")throw Error("two-row census");
```

General hosts still need a way to force a family of profitable rows from the high-codegree region. The matrix ledger is not a solution of either Erdős #600 limit.
