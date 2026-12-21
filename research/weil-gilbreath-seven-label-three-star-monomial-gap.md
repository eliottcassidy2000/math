# Three simultaneous physical star cuts exclude at least 126 trees

Improve the [56-monomial seven-label deficit](https://github.com/eliottcassidy2000/math/blob/c21bdd199d6c407fd9f6a98b6fa319d50d448910/research/hardy-gilbreath-seven-label-physical-gap-56-monomials.md). In normalized route weight the physical leading coefficient is at most
```
C − 126/32^6,
```
where C is the [label-tree relaxation optimum](https://github.com/eliottcassidy2000/math/blob/32966bbfd030c31f1eda4f050486570f72bc15be/research/riemann-gilbreath-seven-label-exact-tree-relaxation.md). The stronger counting statement is that for either relaxed winning host, every physical labeling omits at least 126 distinct spanning-tree monomials before any sign cancellation. This does not establish the exact physical optimum.

## Many stars, counted as a union

As in the [vertex-star exclusion](https://github.com/eliottcassidy2000/math/blob/87e37debf7aa2811e53469ca56815907ea03961e/research/weil-gilbreath-seven-label-physical-cotree-strict-gap.md), a physical core with all 15 distinct label edges must be a connected cubic graph on ten vertices. If some physical vertex has only one or two leaving routes, extend their labels to a two-edge forest. Its full tree extension family is forbidden: the cut isolates the physical vertex. By the exact counts below any two-edge forest of either host lies in at least 192 label trees.

Otherwise the ten physical stars consist of three distinct routes each. The star sets are distinct: two vertices with the same three routes would form a separate two-vertex component. At most six stars can be label triangles, by apex-edge or P4-edge incidence counts. Thus at least four are distinct three-edge forests, each forbidding its full extension family. Take any three of those forests. The minimum size of the **union** of their tree extension families is 126 in both hosts. This allows arbitrary overlap between the three stars; there is no assumption of orthogonal cuts or independent flags. For comparison the minimum union for two distinct three-edge forests is 96 in both hosts.

For an exact check, encode each label tree as a 15-bit set. A superset zeta transform computes the extension count F(S) simultaneously for every possible intersection condition S. For three forests U,V,W, their union count is F(U)+F(V)+F(W)−F(U∪V)−F(U∪W)−F(V∪W)+F(U∪V∪W). The replay evaluates this across all triples of distinct forests.

## Converting support loss to a uniform weight loss

If every route weight is at least 1/32, the 126 missing monomials weigh at least 126/32^6. Otherwise the optimal weight of that edge exceeds 1/20, so its displacement exceeds 3/160. Follow the 56-monomial proof on the constant-free subspace: the optimal operator norm is below 2/3 and the full off-diagonal displacement appears twice. Thus s²=||L*^(-1/2)L L*^(-1/2)−I||_F²>81/51200>(79/2000)². Since the trace is six, the log determinant loss is at least s²/[2(1+s)²]>79²/[2(2079)²]. With X=79² and Y=2(2079)², the absolute tree loss is more than C X/(X+Y)>126/32^6 (use C>1/6100 and the checked rational inequality). The other 39 hosts are bounded below C−126/32^6 by the already verified rational cutoff 0.000165. This is a finite cotree comparison, not an actual-prime assertion.

## Exact replay

```js
function cross(a,b){return Array.from({length:a},(_,i)=>Array.from({length:b},(_,j)=>[i,a+j])).flat();}
const hosts=[[...cross(3,3),...Array.from({length:6},(_,i)=>[i,6])],[...cross(3,4),[3,4],[4,5],[5,6]]];
function choose(v,k,start=0){
 if(!k)return [[]];
 return Array.from({length:v-k-start+1},(_,i)=>i+start).flatMap(i=>choose(v,k-1,i+1).map(x=>[i,...x]));
}
function forest(E,A){
 let p=Array.from({length:7},(_,i)=>i),f=x=>x===p[x]?x:f(p[x]);
 for(let i of A){let [u,v]=E[i];u=f(u);v=f(v);if(u===v)return false;p[u]=v;}return true;
}

function zeta(E){
 const n=1<<15,N=new Uint16Array(n);
 for(const A of choose(15,6))if(forest(E,A))N[A.reduce((s,i)=>s|(1<<i),0)]=1;
 for(let j=0;j<15;j++)for(let s=n-1;s>=0;s--)if(!(s&(1<<j)))N[s]+=N[s|(1<<j)];
 return N;
}
const results=hosts.map(E=>{
const N=zeta(E);const fam=choose(15,3).filter(A=>forest(E,A)).map(A=>A.reduce((s,i)=>s|(1<<i),0));
const f2=choose(15,2).map(A=>A.reduce((s,i)=>s|(1<<i),0));
let p=1e9,q=1e9,dup=1e9, triple=1e9,r=null;
for(let i=0;i<fam.length;i++)for(let j=i+1;j<fam.length;j++){
 const a=fam[i],b=fam[j],d=N[a]+N[b]-N[a|b];if(d<p){p=d;r=[a,b]}
 if(N[a|b]===0)q=Math.min(q,d);if((a&b)===0)dup=Math.min(dup,d);
 for(let k=j+1;k<fam.length;k++){const c=fam[k];triple=Math.min(triple,d+N[c]-N[a|c]-N[b|c]+N[a|b|c]);}
}
return {min2:Math.min(...f2.map(s=>N[s])),pair:p,disjoint:dup,triple,r};
});
for(const r of results)if(r.min2!==192||r.pair!==96||r.triple!==126)throw Error(r);
const X=79n**2n,Y=2n*2079n**2n;
if(81n*4000000n<=X*51200n || X*32n**6n<=126n*6100n*(X+Y))throw Error("rational bound");
```
