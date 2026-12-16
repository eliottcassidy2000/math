# One depleted fiber does not rescue the large-fiber order-62 lift

Continue the [627-edge upper bound without depletion](https://github.com/eliottcassidy2000/math/blob/ec4971c285753cd82370785bcb4f9b24c42622cd/research/erdos600-order62-large-fibers-without-depletion-exact-627.md). For the same order-62 27-line single-page lift, impose a largest fiber of size at least six. With exactly one singleton and no empty fibers, the sharp maximum is **620**. With exactly one empty fiber and no singletons, the maximum is **at most 612**. Combined with the no-depletion result, at least two depleted fibers would be needed for this large-fiber route even to reach the no-depletion record of 627. This does not bound other hosts, cross-page repairs, or Erdős #600 in general.

| Largest size | One singleton, upper bound | One empty fiber, upper bound |
|---:|---:|---:|
| 6 | 620 | 612 |
| 7 | 611 | 585 |
| 8 | 603 | 577 |
| 9 | 591 | 565 |
| 10 | 576 | 552 |
| 11 | 560 | 537 |
| 12 | impossible | 520 |

## Reduction and counted cases

The graph permutations in the replay preserve adjacency and split the ordered pairs with first coordinate fixed into two orbits, represented by (0,1) and (0,7). They are the nonneighbor and neighbor classes. Place a largest fiber of size b at 0 and the only depleted size L (0 or 1) at a representative. Put two copies at every other line and distribute precisely 12−L−b further copies, with no line exceeding b. Every page through an empty fiber has score zero. Through a singleton and sizes j≤k use the upper bound min(3j+k,5j) from the [size-five ledger](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md). Other pages use the exact local recursion there, except (4,6,6) and (5,5,6), where the conservative complete-tripartite bound is sufficient. This explains why the empty-fiber line is only an upper bound, not asserted sharp.

The singleton maximum is attained by size six at 0, size one at 1, size three at [7,13,14,15,16] and size two elsewhere. The replay constructs the graph and checks every edge is in one or two triangles: **160 singly covered and 460 doubly covered**. This uses the same marked-position principle as the [finite seam-bank census](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md): a depleted vertex and the largest one can be related only after their adjacency class is retained.

## Replay

Use the `local` and `schlafli` functions from the [pinned local enumeration](https://github.com/eliottcassidy2000/math/blob/fb0c52826a24875ed8d80c66abd6ef463a34b525/research/erdos600-order62-size-five-fibers-exact-636.md) before each block separately. The scan adds a unit of mass at a time and only rescores its five affected pages.

```js
const output=console.log;

const {tri,edge}=schlafli();
const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]);
const I=(a,b)=>12+P.findIndex(v=>v[0]===Math.min(a,b)&&v[1]===Math.max(a,b));
const m1=Array.from({length:27},(_,x)=>x<12?x%6===0?x+1:x%6===1?x-1:x:I(...P[x-12].map(v=>v===0?1:v===1?0:v)));
const m2=Array.from({length:27},(_,x)=>x<12?Math.floor(x/6)*6+(x+1)%6:I(...P[x-12].map(v=>(v+1)%6)));
const m3=Array.from({length:27},(_,x)=>x<12?(x+6)%12:x);
const m4=[17,13,12,3,4,5,6,7,8,26,25,24,2,1,14,15,16,0,18,19,20,21,22,23,11,10,9];
const perms=[m1,m2,m3,m4];
for(const f of perms)for(let u=0;u<27;u++)for(let v=u+1;v<27;v++)if(edge(u,v)!==edge(f[u],f[v]))throw Error("auto");
const reps=[], seen=new Set;
for(let a=1;a<27;a++){if(seen.has(a))continue;reps.push(a);const O=[[0,a]],Z=new Set(["0,"+a]);for(let j=0;j<O.length;j++){const[u,v]=O[j];for(const f of perms){let x=f[u],y=f[v],z=x+","+y;if(!Z.has(z)){Z.add(z);O.push([x,y]);}}}for(const[u,v] of O)if(u===0)seen.add(v);}
output(reps);
const PAST={"222":12,"223":14,"224":16,"225":17,"233":17,"234":20,"235":22,"244":24,"245":26,"255":30,"333":21,"334":25,"335":28,"344":30,"345":32,"444":36,"355":37,"445":38,"455":44,"555":51};
const cache=new Map;
function val(i,j,k){const a=[i,j,k].sort((x,y)=>x-y),s=a.join(",");if(!cache.has(s)){
  let z;if(!a[0])z=0;else if(a[0]===1)z=Math.min(3*a[1]+a[2],5*a[1]);else if(a[0]*a[1]>20)z=a[0]*a[1]+a[0]*a[2]+a[1]*a[2];else z=PAST[a.join("")]??local(...a).best;
  cache.set(s,z);
 }return cache.get(s);}
const star=Array.from({length:27},(_,i)=>tri.filter(t=>t.includes(i)));
for(let L of [1,0])for(let b=6;b<=12-L;b++){
 let ans={top:0,n:0,w:null};
 for(const v of reps){
  const V=Array(27).fill(2);V[0]=b;V[v]=L;
  const ids=Array.from({length:27},(_,i)=>i).filter(i=>i!==0&&i!==v);
  const z=t=>val(...t.map(i=>V[i]));
  function f(at,K,total){if(K===0){ans.n++;if(total>ans.top){ans.top=total;ans.w=V.slice();}return;}
   for(let a=at;a<ids.length;a++){let i=ids[a];if(V[i]>=b)continue;let D=star[i].reduce((s,t)=>s+z(t),0);V[i]++;f(a,K-1,total-D+star[i].reduce((s,t)=>s+z(t),0));V[i]--;}
  }
  f(0,12-L-b,tri.reduce((a,t)=>a+z(t),0));
 }output({L,b,...ans});}
output([...cache.entries()].filter(([x])=>+x.split(",")[0]*+x.split(",")[1]>20));

```

```js
const output=console.log;

const {tri}=schlafli(),sz=Array(27).fill(2);sz[0]=6;sz[1]=1;for(const i of [7,13,14,15,16])sz[i]=3;let n=0;
const ix=sz.map(s=>{const x=n;n+=s;return x;}),A=Array.from({length:n},()=>new Uint8Array(n)),M=new Map;
for(const t of tri){const [u,v,w]=t.slice().sort((a,b)=>sz[a]-sz[b]),a=sz[u],b=sz[v],c=sz[w],s=[a,b,c].join(",");if(!M.has(s))M.set(s,local(a,b,c).W);const {row,seq}=M.get(s);for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(row[i]>>j&1)A[ix[u]+i][ix[v]+j]=A[ix[v]+j][ix[u]+i]=1;
 for(let l=0;l<seq.length;l++){const[x,y]=seq[l];for(let i=0;i<a;i++)if(x>>i&1)A[ix[u]+i][ix[w]+l]=A[ix[w]+l][ix[u]+i]=1;for(let j=0;j<b;j++)if(y>>j&1)A[ix[v]+j][ix[w]+l]=A[ix[w]+l][ix[v]+j]=1;}}
let counts=[0,0,0];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){let v=0;for(let k=0;k<n;k++)v+=A[i][k]*A[j][k];if(v<1||v>2)throw Error("cap");counts[v]++;}
output({n,counts,masks:[...M.entries()]});

```
