# The one-swap plateau at order 62 is exactly twelve independent hexagons

Start from the published [648-edge witness](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) and its [24 neutral one-swap moves](https://github.com/eliottcassidy2000/each-problem/blob/3efe659660cc3e03bf282c80fdd58c7c6f81bd16/erdos-600/order62-neutral-repair-component-census.md). Its **entire labeled connected component under legal one-edge neutral swaps** is the Cartesian product of twelve 6-cycles, of size
\[
 6^{12}=2,176,782,336.
\]
No member can gain by a move with at most one deletion. This includes arbitrary proposed new edges, not merely edges in the old fiber blocks. It does not exclude larger edits or different cap-two hosts, and does not settle strict comparison at order 62.

## The actual toggles

On the old 27-line host, the big fibers have labels \(0,1,2,3,6,7,10,11\) in the double-six numbering. The page types are 19 of \(222\), 12 of \(322\), and 14 of \(332\).

In each \(322\) mask the published lift deletes an injection matching from the first size-two shore into the size-three shore; the other two blocks are full. Hold the choice of **which** size-two shore fixed and allow all injections of its two named sites into the three big sites. There are six. A one-swap replaces one excluded big label by the sole unused label, holding the other exclusion fixed. Equivalently it swaps the spare symbol with one of the two named exclusions. These two transpositions generate \(S_3\), and their two-regular Cayley graph is a hexagon. Page independence makes all twelve choices coexist.

## Why the component cannot escape into a new old block

A pair of new sites on nonadjacent old vertices, or two sites in the same fiber, has at least **four** common neighbors for *every* assignment of the twelve injection choices. If one old edge is deleted it can lose at most one common neighbor. Thus it cannot be inserted under a cap of two even before considering any extra proposed inserts.

The lower bound is a small base-level calculation. For a fixed endpoint replica and an adjacent fiber of size \(F_w\), its missing-neighbor set there is either empty, a fixed same-label singleton (an intact \(332\) mask), or a singleton with arbitrary label (the variable \(322\) omission block, possibly also empty if the replica is spare). For two fixed endpoint replicas use the **largest possible union** of their two missing sets in each common neighboring fiber. Subtract from \(F_w\), and sum over the old common fibers. Treating the two sides as independent is conservative, even when both belong to the same variable matching. The exact histogram of these lower bounds over all off-block pairs is
\[
 4:12,\ 5:48,\ 6:114,\ 8:56,\ 9:240,\ 10:424,\ 11:160,\ 12:80,\
 13:12,\ 14:12,\ 17:4,\ 22:6,\ 23:8,\ 24:1.
\]

Therefore all eligible new edges of a one-deletion move belong to existing old pair blocks, and their triangles remain in the unique old pages. An unchanged page is already at its local optimum; only the page containing the deleted edge can accept anything. A net gain is impossible since that page was also optimal. Within a \(222\) page there is no neutral swap; within the given \(332\) mask there is none either; within \(322\) there are exactly the two injection moves above. All six injection states are equivalent by relabeling within the page, so checking the initial mask suffices on that page. The Cartesian product is thus both reachable and closed, proving the claim.

## Replay of the base cut

```js
const V=[...Array.from({length:6},(_,i)=>[0,i]),
         ...Array.from({length:6},(_,i)=>[1,i])];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,i,j]);
const link=([a,i,j],[b,k,l])=>a===2&&b===2?
 i!==k&&i!==l&&j!==k&&j!==l:a===2?
 k===i||k===j:b===2?i===k||i===l:a!==b&&i!==k;
const big=new Set([0,1,2,3,6,7,10,11]);
const F=V.map((_,i)=>big.has(i)?3:2), inc=V.map(()=>V.map(()=>null));
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++)
 if(link(V[i],V[j])&&link(V[i],V[k])&&link(V[j],V[k])){
  const S=[i,j,k].sort((a,b)=>F[b]-F[a]);
  for(let m=0;m<3;m++)for(let n=m+1;n<3;n++){
   const u=S[m],v=S[n];
   inc[u][v]=inc[v][u]=m===0&&F[u]===3&&(n===1||F[S[2]]===3)?
                     (F[S[1]]===2?"variable":"fixed"):"full";
  }
 }
const choices=(u,i,w)=>inc[u][w]==="variable"?
 [...Array(F[w]).keys()]:inc[u][w]==="fixed"?[i]:[-1];
const H={};
for(let u=0;u<27;u++)for(let v=u;v<27;v++)if(!inc[u][v])
 for(let i=0;i<F[u];i++)for(let j=u===v?i+1:0;j<F[v];j++){
  let z=0;for(let w=0;w<27;w++)if(inc[u][w]&&inc[v][w]){
   let cut=0;for(const a of choices(u,i,w))for(const b of choices(v,j,w))
    cut=Math.max(cut,Number(a>=0)+Number(b>=0&&a!==b));
   z+=F[w]-cut;
  }
  if(z<4)throw Error("cross-page seam"); H[z]=(H[z]||0)+1;
 }
if(JSON.stringify(H)!=='{"4":12,"5":48,"6":114,"8":56,"9":240,"10":424,"11":160,"12":80,"13":12,"14":12,"17":4,"22":6,"23":8,"24":1}')
 throw Error("cut histogram");
```

The [one-edge crown alignment count](https://github.com/eliottcassidy2000/each-problem/blob/66887bd87ff786380d59cf77a18f04fcbf3f72bd/erdos-600/crown-page-holonomy-exact-counts.md) counts all label choices but asks for simultaneous alignment. Here the choices are deliberately *not* forced aligned; the base cut certifies precisely why the pagewise product of toggles remains closed. The next wider edit radius can engage cross-page seams because the minimum lower bound is four, rather than an arbitrarily large moat.
