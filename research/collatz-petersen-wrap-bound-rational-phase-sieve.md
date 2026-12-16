# Literal Petersen incidence needs at least 30 wraps in the fixed merger progression

The [literal actual-merger construction](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-literal-merger-products-realize-finite-query-matrices.md) allows arbitrary finite incidence matrices using sufficiently many wraps. In the fixed distance-12 progression on either rail, **a common cap of 26 wraps already rules out Petersen** for sufficiently large starting orders. The bound is for a shared-query graph: a selected product must distinguish each of the two incident pairs; we do not even demand that it avoid distinguishing the other pairs. This substantially strengthens the [three-wrap triangle veto](https://github.com/eliottcassidy2000/math/blob/03052758783ebffe81d602e0d6b46ff54865864d/research/collatz-fixed-gap-three-wrap-triangle-obstruction.md). The exact progression-offset refinement below raises this to **at least 30 wraps**. It does not show that 30 suffice.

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


## Exact offset refinement: even 29 wraps do not suffice

The coarse template is deliberately loose. Retaining the actual progression phase in the same finite calculation improves the necessary wrap count to **at least 30**. Write the smallest order as m_*=r+L k and a rational scale as rho=a/b in lowest terms. Keep the exact residual d=b m_i−a m_*. Then m_i/rho−m_*=d/a, and an incident common strip overlap asks for intersection of the two intervals
```
[d/a, (d+g b)/a).
```
The residue condition and the common starting-index condition are precisely
```
d = (b-a)r mod L;
a k = ((b-a)r-d)/L mod b.
```
In particular one cannot independently choose a new progression representative for every candidate band. Retain the congruence k mod b on the state; two such conditions are compatible iff they agree modulo the gcd of the denominators. Pairwise CRT compatibility is sufficient for the whole list. A depth-two search from the root enumerates all possible residuals because each neighboring short interval must overlap the retained one. The plus rail suffices: for a finite rational template the map m_i -> rho_i T−m_i−g, with T a sufficiently large multiple of L times every denominator, sends the common residue to −r−g mod L (the minus rail) and reflects the normalized short intervals. It preserves the relaxed rational cap and all overlaps.

Exploit the exact root geometry of Petersen rather than searching arbitrary ten-node graphs. The three root neighbors have two remaining child sites each. An edge between children cannot stay in one branch, and a child cannot meet *two* children in a different branch (it would make a four-cycle through that branch parent). Therefore the six sites' induced degree-two graph is the alternating branch hexagon ABCABC: splitting into two triangles would violate the girth. This is the genuine ternary Moore constraint used in the replay.

The replay below finds 53 possible first-neighbor states at W=29 and no compatible rooted three-branch hexagon, even before checking whether a discrete product actually falls in the overlaps or whether it touches a third scale. The displayed loop can be changed to W=30, where compatible pair-overlap templates can occur; immediately concluding a literal Petersen read would still be premature.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), frac=(a,b)=>{let g=gcd(a,b);return [a/g,b/g];}, mod=(a,n)=>(a%n+n)%n;
const L=1536,gap=12,r=297;
function inv(a,m){let [x,y,b]=[1,0,m];while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return mod(x,m)}
function go(W){
 const pq=[];for(let a=2;a<=W;a++)for(let b=1;b<a;b++){
 const t=(a-b)*r%L;if(t<b*gap||t-L> -a*gap){pq.push([a,b],[b,a]);}
 }
 const M=new Map();
 function neighbors(x){
   const key=x.join();if(M.has(key))return M.get(key);
   const [a,b,d,k,P]=x,out=new Map();
   for(const [j,i] of pq){
     if(j*a>(W+1)*b||j*a<i*b)continue;
     const [u,v]=frac(j*a,i*b);
     const lo=d*u-gap*v*a,hi=d*u+gap*b*u,rho=mod((v-u)*r,L);
     for(let h=rho+L*Math.floor((lo/a-rho)/L);h*a<hi;h+=L){
       if(h*a<=lo)continue;
       const B=v,f=((v-u)*r-h)/L;
       const z=mod(f*inv(mod(u,B),B),B);if((z-k)%gcd(P,B))continue;
       const y=[u,v,h,z,B];out.set(y.join(),y);
     }
   }
   M.set(key,out);return out;
 }
 const root=[1,1,0,0,1],v=[...neighbors(root).values()];
 const ok=(a,b)=>(a[0]!==b[0]||a[1]!==b[1])&&(a[3]-b[3])%gcd(a[4],b[4])===0;
 for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(ok(v[i],v[j]))
 for(let k=j+1;k<v.length;k++)if(ok(v[i],v[k])&&ok(v[j],v[k])){
   const h=[v[i],v[j],v[k]], base=[root,...h], S=h.map(x=>[...neighbors(x).values()].filter(v=>base.every(w=>ok(v,w))));
   if(S.some(s=>s.length<2))continue;
   const stack=[];
   function rec(d){
     if(d===6)return stack.slice();
     for(const x of S[d%3]){
       if(d&&!neighbors(stack.at(-1)).has(x.join()))continue;
       if(d===5&&!neighbors(x).has(stack[0].join()))continue;
       if(!stack.every(y=>ok(x,y)))continue;
       stack.push(x); const z=rec(d+1);if(z)return z;stack.pop();
     }
     return null;
   }
   const z=rec(0);if(z)return [v.length,[root,...h,...z]];
 }
 return [v.length,false];
}
const z=go(29);
if(z[0]!==53 || z[1])throw Error(JSON.stringify(z));
```
