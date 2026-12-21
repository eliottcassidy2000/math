# Sequential elementary cubic trades cannot cross seven names

[The seven-name witness](erdos-seven-name-cubic-gauge-disjoint-trade.md) used a cube trade and a coordinate exchange. [Parmenides's overlap bound](https://github.com/eliottcassidy2000/abstract-structures/blob/487406b29b6927667d8b9467f77d24b1ccd541e6/concepts/curvature-and-duality/seven-name-cubic-prism-tower-and-double-exchange-obstruction.md) excludes adding two external exchanges independently. A different obstruction holds even if the elementary cube trades are **sequential and overlap arbitrarily**: start anywhere in the six-name gauge family, and no number of elementary cubic trades that remain Boolean after each step can reach eight names.

An elementary trade is adding or subtracting 2 times (x_a−x_b)(x_c−x_d)(x_e−x_f), with six distinct names and bits 0 or 1. The three swaps make this cubic orthogonal to every polynomial of degree at most two: for each lower monomial at least one swap leaves the monomial fixed and negates the product. Its nonzero sites require one of each pair, then two of the remaining four names (48 sites total). The move toggles these sites exactly if the existing word equals the product or its negative throughout the support. That predicate is necessary and sufficient for a legal elementary move and makes the move reversible.

There are 3,150 unordered three-pair matchings to test at each state. The four six-name orbits have sizes 120,240,120,360. Their component sizes, on fixed physical names and fixed initial sign, are 156,268,268,268. Each component has twelve six-name states; the other states all have seven essential names. Here components for different orbit representatives are listed separately, not asserted disjoint up to every ambient relabeling. The explicit seven-name witness is in a 268-state component with a distinguished six-name core {0,2,3,4,5,6}. Twelve states use that core alone, and 64 use it with each one of the four remaining names. Thus every elementary trade chain can change the optional name, but cannot accumulate two optional names in that component.

This is an exact finite obstruction for a generating move set, not a classification of all cubic gauges. A simultaneous interaction with non-Boolean intermediates or a different higher-support component is not excluded.

## Replay

Append this to [Parmenides's replay](https://github.com/eliottcassidy2000/abstract-structures/blob/487406b29b6927667d8b9467f77d24b1ccd541e6/concepts/curvature-and-duality/seven-name-cubic-prism-tower-and-double-exchange-obstruction.md) after it defines pc, X, sw, read, graphs, pent and Q. Sign vectors are packed as 252-bit integers. The support size is ten minus the size of the largest interchangeable class: the omitted coordinates must be interchangeable, and invariance under their permutations makes the values a function of the other coordinates on a fixed-weight slice.

```js
{
 const sh=X.map((_,i)=>1n<<BigInt(i)), lookup=new Map(X.map((x,i)=>[x,i]));
 const moves=[];
 function packageMove(p){
  let a=0n,b=0n;
  for(let i=0;i<X.length;i++){
   let v=1;for(const [j,k] of p)v*=((X[i]>>j)&1)-((X[i]>>k)&1);
   if(v===1)a|=sh[i];if(v===-1)b|=sh[i];
  }
  moves.push([a,b,a|b]);
 }
 function pair(m,p){
  if(!m.length){packageMove(p);return;}
  const [i,...R]=m;for(const j of R)pair(R.filter(t=>t!==j),[...p,[i,j]]);
 }
 function choose(i,a){
  if(a.length===6){pair(a,[]);return;}
  for(let j=i;j<=10-(6-a.length);j++)choose(j+1,[...a,j]);
 }
 choose(0,[]);
 const swaps=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)swaps.push([i,j,X.map(x=>lookup.get(sw(x,i,j)))]);
 function support(v){
  const c=Array.from({length:10},(_,i)=>i);
  for(const [i,j,P] of swaps)if(c[i]!==c[j]&&P.every((r,t)=>Boolean(v&sh[r])===Boolean(v&sh[t]))){
   const z=c[j];for(let t=0;t<10;t++)if(c[t]===z)c[t]=c[i];
  }
  const k=c.map(z=>c.filter(t=>t===z).length),m=Math.max(...k);
  return k.reduce((s,b,i)=>s|(b<m?1<<i:0),0);
 }
 const pack=f=>X.reduce((s,x,i)=>f(x)>0?s|sh[i]:s,0n);
 function visit(seed){
  const seen=new Set([seed]),queue=[seed],h={};
  for(let i=0;i<queue.length;i++){
   const v=queue[i],s=support(v);h[s]=(h[s]||0)+1;
   for(const [a,b,d] of moves){
    const t=v&d;if(t!==a&&t!==b)continue;
    const w=v^d;if(!seen.has(w)){seen.add(w);queue.push(w);}
   }
  }
  return h;
 }
 const perms=[];function perm(z){
  if(z.length===6){perms.push(z);return;}
  for(let i=0;i<6;i++)if(!z.includes(i))perm([...z,i]);
 }
 perm([]);
 const six=Array.from({length:64},(_,i)=>i);
 const charts=perms.map(p=>six.map(x=>p.reduce((s,i,j)=>s|((x>>j&1)<<i),0)));
 const census=new Set(),out=[];
 for(const G of graphs)for(const H of pent){
  const v=six.map(x=>read(x,G,H));if(census.has(v.join(",")))continue;
  const orbit=new Set(charts.map(p=>p.map(i=>v[i]).join(",")));
  for(const z of orbit)census.add(z);
  const h=visit(pack(x=>v[x&63])),r=[0,0];
  for(const [s,n] of Object.entries(h)){
   const k=pc(+s);if(k!==6&&k!==7)throw Error("larger support");r[k-6]+=n;
  }
  out.push([orbit.size,...r].join(","));
 }
 if(moves.length!==3150||census.size!==840||
    out.sort().join("|")!=="120,12,144|120,12,256|240,12,256|360,12,256")throw Error("orbit census");
 if(JSON.stringify(visit(pack(Q)))!=='{"125":12,"127":64,"253":64,"381":64,"637":64}')throw Error("marked core");
}
```
