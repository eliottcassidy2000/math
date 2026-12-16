# Literal Petersen incidence needs at least 27 wraps in the fixed merger progression

The [literal actual-merger construction](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8b017c2c9c72c330/research/collatz-literal-merger-products-realize-finite-query-matrices.md) allows arbitrary finite incidence matrices using sufficiently many wraps. In the fixed distance-12 progression on either rail, **a common cap of 26 wraps already rules out Petersen** for sufficiently large starting orders. The bound is for a shared-query graph: a selected product must distinguish each of the two incident pairs; we do not even demand that it avoid distinguishing the other pairs. This substantially strengthens the [three-wrap triangle veto](https://github.com/eliottcassidy2000/math/blob/03052758783ebffe81d602e0d6b46ff54865864d/research/collatz-fixed-gap-three-wrap-triangle-obstruction.md). It does not show that 27 wraps suffice.

## Exact arithmetic restricts the possible wrap ratios

Write g=12, L=1536, and let the smaller orders m_i all lie in one class r modulo L. At a product P distinguishing a given pair, at least one quotient boundary is crossed; if P<(W+1)m_* with m_* the least m_i, then some 1<=a<=W satisfies
```
a m_i <= P < a(m_i+g).
```
For large m_* the strips of a given table are separated. An edge between two different scales m_i<m_j must share strips with indices a>b: if a=b the two strips cannot overlap by spacing L>g; if a<b their lower endpoints are ordered too far apart for large m_*. Put D=a m_i−b m_j. A necessary condition is
```
-a g < D < b g,     D = (a-b)r mod L.
```
For W<=27 only the centered representatives t or t−L with t=(a−b)r mod L can pass. The two rails give the same permitted pairs (a,b): r_minus=−r_plus−g modulo L, and D -> −D−(a−b)g maps this open interval to itself. In particular up through five wraps there is *no* shared edge, since none of the differences a−b<=4 pays the residue condition. At six there is exactly one permitted wrap pair, (6,1).

## Why the rational sieve is sound

Suppose the shared edges include Petersen and normalize by its smallest order m_* (this only weakens a global common cap if other scales exist). Root at that vertex. Petersen has diameter two, so assign each vertex a rational label rho_i, obtained by multiplying the ratios a/b (or their inverses) along a root path of length at most two. The root label is 1. On any prescribed edge the scaled ratio is within O_W(g/m_*) of the named ratio, hence m_i/m_* differs from rho_i by O_W(g/m_*). Since the set of rational possibilities is finite, for sufficiently large m_* every edge is exactly consistent:
```
a rho_i = b rho_j <= W+1,     rho_i>=1.
```
The inequality is deliberately weak at the boundary. For example, the denominators of the rho_i are at most W²; a nonzero edge discrepancy between rational labels has denominator at most W^4 and cannot persist as m_* grows.

The ten rational labels must be distinct. On an edge the two normalized intervals [m_i/rho_i,(m_i+g)/rho_i) meet, by dividing the physical witness product by the common a rho_i=b rho_j. Thus the normalized left endpoints differ by less than g. If two vertices shared a label rho, their actual orders would differ by less than 2g rho<=2g(W+1), using diameter two again. At W<=27 this is smaller than L, contrary to distinct orders in the same progression.

So all candidates lie in the finite depth-two rational graph from 1, have distinct labels, and must embed Petersen as a (not necessarily induced) subgraph. The replay constructs this graph, prunes vertices of degree less than three, and checks the remaining placements. At W=26 the permitted wrap pairs number 56; there are 574 rational labels and 535 in the three-core, but no rooted Petersen placement. Monotonicity in W also excludes smaller caps. At W=27 the coarse rational relaxation admits a placement, so the bound cannot be raised merely by repeating this particular relaxation. The lift still has to reconcile actual residue shifts, single-cell products, and unwanted overlaps.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const fr=(a,b)=>{const g=gcd(a,b);return [a/g,b/g];};
const nbr=Array.from({length:10},()=>[]);
for(let i=0;i<5;i++)for(const [a,b] of [[i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]]){nbr[a].push(b);nbr[b].push(a);}
function go(W,r){
 const pq=[];for(let a=2;a<=W;a++)for(let b=1;b<a;b++){
 const t=(a-b)*r%1536;
 if(t<b*12||t-1536> -a*12){pq.push([a,b]);pq.push([b,a]);}
 }
 const V=new Map([["1,1",[1,1]]]);
 for(let d=0;d<2;d++)for(const x of [...V.values()])for(const [a,b] of pq){
   if(a*x[0]>(W+1)*x[1]||a*x[0]<b*x[1])continue;
   const y=fr(a*x[0],b*x[1]);V.set(y.join(),y);
 }
 const m=[...V.values()],idx=new Map(m.map((v,i)=>[v.join(),i]));
 const E=m.map(x=>new Set(pq.flatMap(([a,b])=>{
   if(a*x[0]>(W+1)*x[1]||a*x[0]<b*x[1])return [];
   const j=idx.get(fr(a*x[0],b*x[1]).join()); return j===undefined?[]:[j];
 })));
 let T=new Set(m.map((x,i)=>i));while(true){const S=new Set([...T].filter(i=>[...E[i]].filter(j=>T.has(j)).length>=3));if(S.size===T.size)break;T=S;}
 if(!T.has(0)||T.size<10)return [pq.length/2,m.length,T.size,T.has(0),false];
 const c=Array(10).fill(-1);const used=new Set([0]);c[0]=0;
 function rec(d){
  if(d===10)return c.map(i=>m[i]);
  let best=null,j=-1;
  for(let a=1;a<10;a++)if(c[a]<0){
    const next=[...T].filter(i=>!used.has(i)&&nbr[a].every(b=>c[b]<0||E[c[b]].has(i)));
    if(!next.length)return false;
    if(!best||best.length>next.length){best=next;j=a;}
  }
  for(const i of best){c[j]=i;used.add(i);const z=rec(d+1);if(z)return z;used.delete(i);c[j]=-1;}
  return false;
 }
 return [pq.length/2,m.length,T.size,T.has(0),rec(1)];
}
const low=go(26,297),next=go(27,297);
if(low[0]!==56||low[1]!==574||low[2]!==535||!low[3]||low[4])
  throw Error(JSON.stringify(low));
if(!next[4])throw Error("unexpectedly empty relaxation at 27");
```

The coding and curvature comparison now has a cost in the physical frame: a Petersen check can be made out of literal table parity, but the low-wrap regime cannot buy it for free. Archive transfers: [multiclock layer cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggest gluing admissible local ratios before pricing reads; [globally supported tournament readouts](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) separate detecting an edge from implementing it at a physical aperture; [Pollock local density](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) supplies the caution that a feasible rational template is not an integer realization.
