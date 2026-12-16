# Exact small-deletion repair costs at the equal-ratio 3617 wheel

The [prefix-hole replacement census](https://github.com/eliottcassidy2000/math/blob/9b6b1a553651bbf48abe888498bcfb697955ae1d/research/gilbreath-3617-pin-prefix-holes-excludes-40.md) asks whether a rival can remain at the minimum size. The [full uniqueness certificate](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md) already settles that for every replacement count. Here is a different, sharp question: after deleting named tiles of that minimum, how many *foreign* tiles actually repair them, with all other reference tiles held fixed? A deleted tile cannot be reinserted.

| Reference tiles deleted | Exact number of foreign tiles needed : number of deletion sets |
|---:|:---|
| 1 | 3: 1; 4: 450 |
| 2 | 5: 1; 6: 455; 7: 2708; 8: 98311 |
| 3 | 7: 1; 8: 915; 9: 7690; 10: 209157; 11: 1102427; 12: 13867235 |

The unique best sites in the three rows are respectively **6**, **{6,12}**, and **{6,12,18}** (coordinates relative to the restored tile in the reference coset, not physical marks). For the triple, zero-based foreign (type, lane-0 coordinate) addresses are (5,6), (1,15), (5,12), (1,21), (5,18), (1,27), (6,272). The six repeated repairs cover lanes 0 through 6 at each site; the last hits lane 7 at 12 and 18, while the existing prefix already covers lane 7 at 6.

## Exact reduction

Use the same eight lanes and fixed prefix cells as the named-pin solver. In each missing reference coordinate x, keep exactly the requirements (j,x) not covered by the prefix. For every such pair and each of seven nonreference log colors, there is exactly one foreign tile hitting the pair. Collect all their masks on the requirements. Duplicate masks and strict submasks can be discarded for the optimum: replacing a submask by its superset cannot hurt. The optimal cover of X is one plus the minimum of cover(X minus M) over masks M through the least remaining requirement. The empty mask costs zero. Restoring the distinguished tile at 0 is book-keeping only; x=0 cannot be deleted. Full cover here means the original wheel as in the linked notes; no requirement is imposed on extra multiplicities.

The translation compression is the same distinction between address geometry and pinned protection used in the [abstract atlas wheel bridges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-ratio-transversal-cubes-and-safe-wheel-bridges.md). Put an edge between deleted coordinates when their difference is in the union of within-tile shift differences. A tile cannot contribute to two different components, so the optimum is the sum over components. Connected triples have a vertex adjacent to both others. Translating that vertex to zero yields a pair of distinct elements of the 46-element difference set. Taking the lexicographically least anchored representative under cyclic rotation gives 785 shapes. No nonidentity translation preserves a triple (3 does not divide 452). For each shape, skip the three shifts hitting coordinate zero; calculate all shifts touching a prefix coordinate individually. The other shifts have exactly the same optimum because all eight lanes translate together. The disconnected triples use the precomputed optimum of their unique connected pair, or three singletons. Row totals are 451, 101475, and 15187425. This is an exact finite synthetic-wheel repair law, not a consecutive-prime or Gilbreath result.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
function solve(R, cert=false){
 const pts=R.flatMap(x=>F.flatMap((f,j)=>f.includes(x)?[]:[[j,x]])), n=pts.length;
 const D=new Map;
 for(let k=0;k<n;k++){
  const [j,x]=pts[k];
  for(let i=0;i<7;i++){
   const z=i*N+mod(x-S[i][j]);D.set(z,(D.get(z)||0)|1<<k);
  }
 }
 const id=new Map;
 for(const [z,m] of D) id.set(m,z);
 const ms=[...id.keys()].filter(x=>x&(x-1));
 const maximal=ms.filter(x=>!ms.some(y=>x!==y&&(x&y)===x));
 let agg=maximal.reduce((x,y)=>x|y,0), isolated=((1<<n)-1)^agg;
 for(let a=isolated;a;a&=a-1) maximal.push(a&-a);
 const by=pts.map((_,i)=>maximal.filter(x=>x>>i&1)), next=new Map, memo=new Map([[0,0]]);
 function rec(x){
  if(memo.has(x))return memo.get(x);
  const opts=by[31-Math.clz32(x&-x)];let best=n+1;
  for(const m of opts){let k=1+rec(x&~m);if(k<best){best=k;if(cert)next.set(x,m);}}
  memo.set(x,best);return best;
 }
 let x=(1<<n)-1; const v=rec(x), out=[];
 if(cert)while(x){let m=next.get(x),z=id.get(m);out.push([Math.floor(z/N),z%N]);x&=~m;}
 return cert?{v,pts,out}:v;
}
const single={},pair={},examples={},starts=[...Array(451)].map((_,i)=>i+1);
for(const a of starts){
 const v=solve([a]);single[v]=(single[v]||0)+1;examples['s'+v]??=[a];
 for(let b=a+1;b<N;b++){
  const v=solve([a,b]);pair[v]=(pair[v]||0)+1;examples['p'+v]??=[a,b];
 }
}
const certs=Object.fromEntries(Object.entries(examples).map(([k,R])=>[k,{R,...solve(R,true)}]));

if(JSON.stringify(single)!=='{"3":1,"4":450}' || JSON.stringify(pair)!=='{"5":1,"6":455,"7":2708,"8":98311}')throw Error('pair census');
const D=new Map;
 for(let k=0;k<n;k++){
  const [j,x]=pts[k];
  for(let i=0;i<7;i++){
   const z=i*N+mod(x-S[i][j]);D.set(z,(D.get(z)||0)|1<<k);
  }
 }
 const id=new Map;
 for(const [z,m] of D) id.set(m,z);
 const ms=[...id.keys()].filter(x=>x&(x-1));
 const maximal=ms.filter(x=>!ms.some(y=>x!==y&&(x&y)===x));
 let agg=maximal.reduce((x,y)=>x|y,0), isolated=((1<<n)-1)^agg;
 for(let a=isolated;a;a&=a-1) maximal.push(a&-a);
 const by=pts.map((_,i)=>maximal.filter(x=>x>>i&1)), next=new Map, memo=new Map([[0,0]]);
 function rec(x){
  if(memo.has(x))return memo.get(x);
  const opts=by[31-Math.clz32(x&-x)];let best=n+1;
  for(const m of opts){let k=1+rec(x&~m);if(k<best){best=k;if(cert)next.set(x,m);}}
  memo.set(x,best);return best;
 }
 let x=(1<<n)-1; const v=rec(x), out=[];
 if(cert)while(x){let m=next.get(x),z=id.get(m);out.push([Math.floor(z/N),z%N]);x&=~m;}
 return cert?{v,pts,out}:v;
}

const D=[...new Set(S.flatMap(s=>s.flatMap(x=>s.map(y=>mod(x-y)))))].filter(x=>x).sort((x,y)=>x-y);
const shapes=new Map;
for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
 const x=D[i],y=D[j], A=[[x,y],[y-x,N-x],[N-y,N-y+x]];
 const [a,b]=A.sort((a,b)=>a[0]-b[0]||a[1]-b[1])[0];
 shapes.set(a*N+b,[0,a,b]);
}
let triples={}, clean={}, special={}, ex={};const Q=[...new Set(F.flat())];
for(const shape of shapes.values()){
 const bad=new Set(shape.map(x=>mod(-x)));
 const dirty=new Set(Q.flatMap(q=>shape.map(x=>mod(q-x))).filter(t=>!bad.has(t)));
 const t=[...Array(N).keys()].find(t=>!dirty.has(t)&&!bad.has(t));
 const R=shape.map(x=>mod(x+t)),v=solve(R);
 clean[v]=(clean[v]||0)+N-bad.size-dirty.size;
 ex[v]??=R;
 for(const t of dirty){
   const R=shape.map(x=>mod(x+t)),v=solve(R);
   special[v]=(special[v]||0)+1;ex[v]??=R;
 }
}
for(let v of new Set([...Object.keys(clean),...Object.keys(special)]))triples[v]=(clean[v]||0)+(special[v]||0);
const DD=new Set(S.flatMap(s=>s.flatMap(x=>s.map(y=>mod(x-y)))));DD.delete(0);
const adj=Uint8Array.from({length:N},(_,i)=>DD.has(i)), s=new Uint8Array(N),p=new Uint8Array(N*N);
for(let a=1;a<N;a++){s[a]=solve([a]);for(let b=a+1;b<N;b++)if(adj[b-a])p[a*N+b]=solve([a,b]);}
let hist={},total=0;
for(let a=1;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){
 const x=adj[b-a],y=adj[c-a],z=adj[c-b];if(x+y+z>=2)continue;
 let v=x?p[a*N+b]+s[c]:y?p[a*N+c]+s[b]:z?p[b*N+c]+s[a]:s[a]+s[b]+s[c];hist[v]=(hist[v]||0)+1;total++;
}

for(const [k,v] of Object.entries(hist))triples[k]=(triples[k]||0)+v;
if(shapes.size!==785||JSON.stringify(triples)!=='{"7":1,"8":915,"9":7690,"10":209157,"11":1102427,"12":13867235}')throw Error('triple census');
if(String(ex[7])!=='6,12,18')throw Error('sharp example');
console.log(single,pair,triples,solve([6,12,18],true));
```
