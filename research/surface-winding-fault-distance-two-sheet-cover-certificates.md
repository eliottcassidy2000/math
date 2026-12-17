# Two-sheet certificates for fault-tolerant periods on an orientable surface

Take a cellularly embedded graph on a connected closed orientable genus-g surface. Valid additive edge reports in a nontrivial abelian group are closed on faces; we want all their periods, not all raw edge values. Assign each dual edge weight 1 if its primal edge is read and 0 otherwise. Wider nonnegative weights are also allowed for the minimum-cost ambiguity variant.

**The fault distance is the minimum, over 2g two-sheeted dual graph covers and all dual vertices v, of the distance from (v,0) to (v,1).** There is no need to enumerate essential cycles or build one cover with 2^(2g) sheets. The 2g covers come from any basis for the mod-2 homology coordinates of the dual graph inherited from the surface. In each cover, a dual edge toggles the sheet exactly when its basis coordinate is 1. In the unit read cost case, 0–1 BFS from each original vertex in each double cover computes the certificate in O(g V (V+E)) graph time after coordinates are constructed. It also returns a named cycle witnessing failure.

## Proof

A closed primal difference is a divergence-free dual flow. On its support, choose a forest and eliminate each off-forest coefficient with its fundamental cycle. If all simple cycles in the support are homologically trivial, its winding vanishes. Conversely a simple dual cycle with nonzero integral homology produces a genuine period change by putting a nonzero coefficient of the report group on it, with coherent orientation. The reason this works for *every* nontrivial abelian group is that an embedded essential-homology simple loop has primitive integral class: cut along the nonseparating loop, then join the two resulting boundary copies by an arc, giving a dual curve with intersection ±1. A separating simple loop has homology zero. In particular a simple nonzero class is visible by at least one mod-2 coordinate, even though an arbitrary integral flow can be even in all coordinates. Thus it suffices to look for a shortest nonzero-parity closed walk, minimizing over coordinates. Each such walk has odd sheet change and decomposes into simple cycles, at least one of which changes the sheet and costs no more since weights are nonnegative. This proves equality and the witness claim. For t wrong values and s erasures, recover exactly when distance is strictly greater than 2t+s; if lower, split the induced differing read positions between the two error sets and mark erasures as necessary.

The proof is about **all** periods: using one fixed mod-2 coordinate in place of the basis can miss an essential loop orthogonal to that coordinate. If the target is only one named period over the integers, its evaluation on a simple loop may be a nonzero even integer, so a single mod-2 test for that period does not give the analogous selective theorem. For example primitive class (2,1) defeats the first-coordinate parity test despite changing the first integral period.

## Paley torus check

Use the two primal triangle evaluations from the [shared-edge calculation](https://github.com/eliottcassidy2000/math/blob/5160624691a31c930a388e1bf0b788b7f83e67c6/research/ramanujan-paley-torus-shared-edge-syndrome-sharp-distance-six.md) as dual parity labels. The lifted short paths give:

| Omitted edges | Cover distances | All-period distance |
|---|---|---:|
| none | 6, 6 | 6 |
| 03,04 | 5, 5 | 5 |
| 01,02 | 5, 4 | 4 |
| 01,02,04,12,14,15,23,24,34 | 3, 3 | 3 |
| first clean five-edge bank's 16 omissions in the replay | 1, 1 | 1 |

This is a robust computational counterpart to [Shannon's clean gluing-rank criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5fb7d7cf059271f853dc322e53cfc866ba92a35f/abstract-concepts/surface-observer-recovery-from-complement-genus-and-gluing-cycles.md): it finds the cheaper physical change *before* contracting its support. It does not construct an arithmetic surface or an absolute shtuka.

Archive cues: [the unique outdegree port](https://github.com/eliottcassidy2000/math/commit/f024ffb89ae48ca06f7e45d57c4ac9d9b650e00a), [additive monodromy orbit-sum](https://github.com/eliottcassidy2000/math/commit/dd9d10cf197164bd4868fcdad0899dd424fc6455), and [the four-bit demicube polar](https://github.com/eliottcassidy2000/math/commit/01aa7ef74f770903cba8245f112c59b65c7e1be7). These suggested identifying a physical coordinate, replacing product-level information by a linear tag, and using several minimal observers rather than one large state space, respectively.

The short replay below uses ordinary Dijkstra selection for simplicity; the weighted zero/one case can use a deque.
```js
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}

const T=[V(0,1,2),V(0,2,4)];
function bitDist(O,Tk){
 let ans=Infinity;
 for(let u=0;u<adj.length;u++){
  const n=2*adj.length,D=Array(n).fill(Infinity),used=Array(n).fill(false);D[2*u]=0;
  for(let k=0;k<n;k++){
   let v=-1;for(let j=0;j<n;j++)if(!used[j]&&(v<0||D[j]<D[v]))v=j;
   if(v<0||D[v]===Infinity)break;
   used[v]=true;
   for(const [h,e] of adj[v>>1]){
     const z=2*h+((v&1)^(Tk[e]&1)),w=O.has(e)?0:1;
     if(D[v]+w<D[z])D[z]=D[v]+w;
   }
  }
  ans=Math.min(ans,D[2*u+1]);
 }
 return ans;
}
const A=[[],["03","04"],["01","02"],["01","02","04","12","14","15","23","24","34"],["01","02","03","04","05","06","12","13","14","15","16","23","24","34","35","36"]];
for(const o of A){const O=new Set(o.map(x=>id(...x.split("").map(Number))));console.log([o,T.map(x=>bitDist(O,x))]);}

```
