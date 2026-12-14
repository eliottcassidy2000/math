# Unequal fibers give 969 cap-two edges on the 81-vertex polar comparison

The [945-edge triple lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md) uses equal fibers on the 27-line graph. With sizes **two, three and four** on that same base we get **969 edges on 81 vertices**, with 150 one-page and 819 two-page edges. The preceding polar cap-one host has 810 edges, so substituting this one factor in any polar tensor gives edge ratio **323/270**, while retaining cap two. These are explicit host comparisons; they do not bound the unrestricted Erdős #600 gap from below at orders 81^k.

## Keep each unique page, vary its three fiber sizes

Use the [double-six presentation](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md), numbered 0 through 5. The first six vertices are a_i, the next six b_i, and the remaining fifteen c_ij in lexicographic order. The sizes in this order are
```
3,4,4,2,2,2 | 2,3,3,3,3,3 | 2,4,2,4,2,4,4,3,4,3,3,3,3,3,3.
```
They sum to 81. At each of the 45 base triangles, use a tripartite mask on just its three fibers with all edge codegrees 1 or 2. The relevant template counts and frequencies are:

| Sizes | Maximum local edges | Frequency |
|---|---:|---:|
| 222 | 12 | 2 |
| 224 | 16 | 2 |
| 233 | 18 | 18 |
| 234 | 20 | 6 |
| 244 | 24 | 1 |
| 334 | 25 | 7 |
| 344 | 30 | 9 |

Their sum is 969. Each pair of base fibers occurs together in only one page triangle, so the edge prescriptions never conflict, and every triangle in the lift projects to a base page. The replay checks adjacency and all actual codegrees in the expanded 81-vertex graph, separately from the local optimization. The search that found this size assignment is not an optimality certificate over all size assignments.

The local maximum calculation keeps one bipartite block F between the two larger parts. For each site in the first part, choose its two neighbor sets; their induced rectangle in F must have degree one or two at each selected vertex or the corresponding spoke would be illegal. The covered edge sets of these rectangles must then cover F exactly once or twice at every edge. We enumerate F up to row/column permutations, then choose the unordered multiset of allowed rectangles, carrying two masks for edges already covered once or twice. The 4,4,4 maximum is 36, agreeing with the [aligned four-fiber theorem](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md).

## One exact optimization subproblem

Restrict to one marked vertex a₀ of size three, thirteen vertices S of size four, and thirteen of size two. A triangle not through the mark has local score 12+4t+4 binom(t,2), where t is its number of vertices in S. A triangle through the mark adds 2+2t to this same formula. Consequently the exact optimized lift score for S is
$$
 810+4 e_G(S)+2|N_G(a_0)\cap S|.
$$
This uses the marked-neighbor count, not just the induced edge density. Enumerating the 10,400,600 choices of thirteen labels gives a maximum of **956** in this restricted family. An attaining S consists of a₁,…,a₅, all six b-labels, and c₁₂,c₃₄; it has 34 induced edges and five neighbors of the mark. The 969 witness leaves this subfamily by keeping more size-three marks, not by exceeding a template maximum.

Compare the [atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md): unique pages make the local masks compose; the new optimization variable is the **shared** fiber size, appearing in every page through that vertex. Arbitrary independent size choices on page triangles would not realize a graph of the claimed order.

## Replay

```javascript
function opt(A,B,C) {
 const U=(1<<(B*C))-1,pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
 let best=0,w=null,canonical=0,steps=0;
 function perms(n){let out=[];function dfs(a){if(a.length===n){out.push(a);return;}for(let i=0;i<n;i++)if(!a.includes(i))dfs([...a,i]);}dfs([]);return out;}
 // Against every column permutation, lexicographically sort the rows.
 const maps=perms(C).map(p=>Array.from({length:1<<C},(_,x)=>p.reduce((s,i,j)=>s|((x>>i&1)<<j),0)));
 function canon(F){
  const RR=Array.from({length:B},(_,i)=>(F>>(i*C))&((1<<C)-1));
  if(RR.some((x,i)=>i&&x<RR[i-1]))return false;
  for(const map of maps){let x=mapRows(RR,map);if(x<F)return false;}return true;
 }
 function mapRows(R,M){return R.map(x=>M[x]).sort((a,b)=>a-b).reduce((s,x,i)=>s|(x<<(i*C)),0);}
 for(let F=U;F>=0;F--){
  const E=pop(F);if(E+A*(B+C)<=best||!canon(F))continue;canonical++;
  let options=[];
  for(let rb=1;rb<1<<B;rb++)for(let rc=1;rc<1<<C;rc++){
   let X=0,cc=Array(C).fill(0),good=true;
   for(let i=0;i<B;i++)if(rb>>i&1){
    const r=(F>>(i*C))&rc,d=pop(r);
    if(d<1||d>2){good=false;break;}
    X|=r<<(i*C);for(let j=0;j<C;j++)cc[j]+=r>>j&1;
   }
   if(good&&cc.every((d,j)=>!(rc>>j&1)||(1<=d&&d<=2)))options.push([X,pop(rb)+pop(rc),rb,rc]);
  }
  let union=0,lo=0;for(const [x] of options)union|=x;
  if(union!==F)continue;
  options.push([0,0,0,0]);options.sort((a,b)=>b[1]-a[1]);
  function dfs(i,k,S,D,e,word){
   steps++;
   if(!k){if(S===F&&E+e>best){best=E+e;w=[F,word];}return;}
   for(let j=i;j<options.length;j++){
    const [X,d,rb,rc]=options[j];if(E+e+k*d<=best)break;
    if((D&X)!==0||pop(F&~(S|X))>2*(k-1)*Math.min(B,C))continue;
    dfs(j,k-1,S|X,D|(S&X),e+d,[...word,[rb,rc]]);
   }
  }
  dfs(0,A,0,0,0,[]);
 }
 return {A,B,C,best,w,canonical,steps};
}
function verify(){
 const V=[...Array.from({length:6},(_,i)=>[0,i]),...Array.from({length:6},(_,i)=>[1,i])];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,i,j]);
 const edge=([a,i,j],[b,k,l])=>a===2&&b===2?(i!==k&&i!==l&&j!==k&&j!==l):a===2?(k===i||k===j):b===2?(i===k||i===l):a!==b&&i!==k;
 const adj=V.map((v,i)=>V.reduce((m,w,j)=>m|(i!==j&&edge(v,w)?1<<j:0),0));
 const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 for(let i=0;i<27;i++){if(pc(adj[i])!==10)throw Error("degree");for(let j=0;j<i;j++)if(pc(adj[i]&adj[j])!==((adj[i]>>j)&1?1:5))throw Error("pages");}

 const d=[1,2,2,0,0,0,0,1,1,1,1,1,0,2,0,2,0,2,2,1,2,1,1,1,1,1,1].map(x=>x+2),
       F=d.map((n,i)=>Array.from({length:n},(_,j)=>d.slice(0,i).reduce((a,b)=>a+b,0)+j)),
       P=Array.from({length:d.reduce((a,b)=>a+b)},()=>new Set());
 const cache=new Map(),hist={};
 const add=(i,j)=>{if(i===j||P[i].has(j))throw Error("duplicated edge");P[i].add(j);P[j].add(i);};
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++)
  if(edge(V[i],V[j])&&edge(V[i],V[k])&&edge(V[j],V[k])){
   const I=[i,j,k].sort((a,b)=>d[a]-d[b]),[A,B,C]=I.map(x=>d[x]),K=[A,B,C].join("");
   if(!cache.has(K))cache.set(K,opt(A,B,C).w);hist[K]=(hist[K]||0)+1;
   const [M,W]=cache.get(K);
   for(let x=0;x<B;x++)for(let y=0;y<C;y++)if(M>>(x*C+y)&1)add(F[I[1]][x],F[I[2]][y]);
   for(let x=0;x<A;x++){
    const [b,c]=W[x];
    for(let y=0;y<B;y++)if(b>>y&1)add(F[I[0]][x],F[I[1]][y]);
    for(let y=0;y<C;y++)if(c>>y&1)add(F[I[0]][x],F[I[2]][y]);
   }
  }
 let pages=[0,0,0];
 for(let i=0;i<P.length;i++)for(const j of P[i])if(j>i){
   let x=[...P[i]].filter(v=>P[j].has(v)).length;if(x<1||x>2)throw Error("illegal pages");pages[x]++;
 }
 const dh={};for(const x of P)dh[x.size]=(dh[x.size]||0)+1;
 if(P.length!==81||pages[1]+pages[2]!==969)throw Error("totals");
 return {vertices:P.length,pages,hist,dh,marks:d};
}
console.log(verify());
function search(){
 const V=[...Array.from({length:6},(_,i)=>[0,i]),...Array.from({length:6},(_,i)=>[1,i])];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,i,j]);
 const edge=([a,i,j],[b,k,l])=>a===2&&b===2?(i!==k&&i!==l&&j!==k&&j!==l):a===2?(k===i||k===j):b===2?(i===k||i===l):a!==b&&i!==k;
 const adj=V.map((v,i)=>V.reduce((m,w,j)=>m|(i!==j&&edge(v,w)?1<<j:0),0));
 const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 for(let i=0;i<27;i++){if(pc(adj[i])!==10)throw Error("degree");for(let j=0;j<i;j++)if(pc(adj[i]&adj[j])!==((adj[i]>>j)&1?1:5))throw Error("pages");}
 let best=0,bS=0,n=0;
 function walk(i,k,S,e,z){if(k===0){n++;let w=4*e+2*z;if(w>best){best=w;bS=S;}return;}for(let x=i;x<=27-k;x++)walk(x+1,k-1,S|1<<x,e+pc(adj[x]&S),z+((adj[0]>>x)&1));}
 walk(1,13,0,0,0);
 return {n,best,E:810+best,S:V.filter((_,i)=>(bS>>i)&1),e:V.reduce((s,v,i)=>s+((bS>>i)&1?pc(adj[i]&bS):0),0)/2,d:pc(adj[0]&bS)};
}
console.log(search());
```
