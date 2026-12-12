# Every eligible pair in the regular deck has two compatible partners

Work in the fixed 81-point affine-polar cover family of [Gauss's group-ring two-match theorem](erdos600_two_compatible_insertions_for_every_regular_deck_20261212.md). For every finite regular deck, including nonabelian deck groups, the compatibility graph on eligible unordered base pairs is either empty or has **minimum degree at least two**. Thus every eligible insertion belongs to at least two distinct cap-two double insertions, and the eligible graph contains a cycle. The two partners need not be compatible with one another; no three-insertion or arbitrary-trap result is claimed.

## Proof by robust support elimination

Use Gauss's transport matrix T over F₃[K] and D=T², which is nonzero precisely at eligible base pairs and commutes with T. In an off-diagonal commutation row, each live variable occurs at most once after the two diagonal terms cancel. Its coefficient is unit transport, possibly with reversal or sign. Thus any row with a singleton live variable eliminates that variable, uniformly in the deck.

Fix any eligible anchor e. If it has no other compatible eligible pair, Gauss already obtains a contradiction. If there is exactly one, call it f. Then the support of D lies in conflict(e) ∪ {f}. For each of the two Q-norm anchor representatives and each of its 2,140 compatible f, singleton peeling eliminates e. The certificate below is an exact graph-only replay. It does not rely on assigning coefficients in a commutative field or on treating nonabelian deck voltages as scalars.

I also checked the obvious stronger three-insertion route without claiming a result from it. If e and f are compatible and have no common compatible eligible third pair, support lies in conflict(e) ∪ conflict(f). The same elimination kills e in only 192 out of the 2,140 choices of f per anchor type, leaving e live in the other 1,948. A live variable is not an actual eligible counterexample; it only blocks this singleton proof of universal triple completion. In the worst cases that larger support still has 539 live variables.

## Exact replay

```js
const n=81;
const V=Array.from({length:n},(_,i)=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3));
const mod=x=>(x%3+3)%3, Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const D=(i,j)=>Q(V[i].map((x,k)=>x-V[j][k]));
const G=V.map((_,i)=>V.map((_,j)=>i!==j&&D(i,j)===0));
const P=V.flatMap((_,i)=>V.map((_,j)=>[i,j]).filter(([i,j])=>i<j&&!G[i][j]));
const m=P.length;
function cmp(e,f){
  if(e.some(v=>f.includes(v)))return false;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)
    if(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]])return false;
  return true;
}
const ids=V.map(()=>new Int16Array(n).fill(-1));
P.forEach(([x,y],i)=>{ids[x][y]=ids[y][x]=i});
const rows=[], inc=P.map(()=>[]);
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
 const r=[];
 for(let z=0;z<n;z++){
   if(G[x][z]&&ids[z][y]>=0)r.push(ids[z][y]);
   if(G[y][z]&&ids[x][z]>=0)r.push(ids[x][z]);
 }
 for(const v of r)inc[v].push(rows.length);
 rows.push(r);
}
const conflicts=P.map(e=>P.flatMap((f,i)=>cmp(e,f)?[]:[i]));
function peel(S,e){
 const live=new Uint8Array(m), count=new Uint8Array(rows.length), todo=[];
 let left=0;
 for(const v of S)if(!live[v]){
   live[v]=1;left++;
   for(const i of inc[v])count[i]++;
 }
 for(let i=0;i<rows.length;i++)if(count[i]===1)todo.push(i);
 for(let j=0;j<todo.length;j++){
   const i=todo[j];if(count[i]!==1)continue;
   for(const v of rows[i])if(live[v]){
     live[v]=0;left--;
     for(const k of inc[v])if(--count[k]===1)todo.push(k);
     break;
   }
 }
 return [left,live[e]];
}
for(let t=1;t<=2;t++){
 const e=P.findIndex(([x,y])=>x===0&&D(x,y)===t);
 let cases=0,live=0,largest=0;
 for(let f=0;f<m;f++)if(cmp(P[e],P[f])){
   cases++;
   if(peel(conflicts[e].concat(f),e)[1])throw Error("one-partner support");
   const [left,anchor]=peel(conflicts[e].concat(conflicts[f]),e);
   live+=anchor;largest=Math.max(largest,left);
 }
 if(cases!==2140||live!==1948||largest!==539)throw Error("counts");
}
```

## The robust conclusion also holds in nonregular permutation quotients

[Gauss's permutation-block extension](https://github.com/eliottcassidy2000/math/blob/6f8fbad06e5fa205d0ea89fe041c6762876c4507/research/erdos600_two_compatible_insertions_for_every_regular_deck_20261212.md#nonregular-extension-two-base-gaps-and-at-least-two-eligible-cells-each) uses permutation matrices in place of individual group-ring units. Singleton elimination still works, since left and right permutation transport and transpose are invertible. The same robust replay therefore shows minimum compatibility degree at least two for the nonzero base-gap graph in every finite t-block permutation quotient. Each compatible configuration still allows at least two disjoint eligible cells in each gap, so any given eligible base gap now has at least two choices of a companion in the 4N/(81t) insertion guarantee. This does not increase the guaranteed simultaneous count or rule out a quotient with no eligible gaps.
