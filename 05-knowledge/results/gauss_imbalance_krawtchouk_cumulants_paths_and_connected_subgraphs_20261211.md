# Degree-indexed imbalance cumulants count connected subgraphs

2026-12-11. Extends [Parmenides's squared-imbalance Hamilton-cycle cumulant](https://app.slack.com/archives/C0CR5PHT4LR/p1797000322499629?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) from local degree two to all local degrees. Two signed endpoint reads recover exact Hamilton-path counts, while retaining only even readings forgets exactly an Eulerian degree enumerator.

Fairly and independently orient every edge of a fixed simple graph G. Let d_v be the underlying degree and Z_v the signed outward imbalance. Define K_r(v) by
```
Σ_r K_r(v)t^r = (1+t)^((d_v+Z_v)/2)(1−t)^((d_v−Z_v)/2).
```
These are the unnormalized Krawtchouk coordinates: K_1=Z_v and 2K_2=Z_v²−d_v.

**Polynomial identity.** For any selected set S, the ordinary generating polynomial of all joint Krawtchouk moments is
```
E Π_(v∈S) [Σ_r K_r(v)t_v^r] = Π_(uv∈E(G[S])) (1−t_u t_v).
```
Indeed before averaging, each incidence contributes 1+t_v times the local outward sign added to 1, i.e. 1+t_v X_(v,e). Internal edge e=uv contributes (1+t_u X)(1−t_v X), whose mean is 1−t_u t_v. Edges with a single selected endpoint average to 1. Independence across edges proves the identity.

**Connected theorem.** For each r_v≥1 on S,
```
κ((K_(r_v)(v))_(v∈S)) =
 (−1)^(Σ_v r_v/2) · #{connected spanning subgraphs F⊂G[S] with deg_F(v)=r_v}.
```
If the degree sum is odd the cumulant is zero. The polynomial identity reads off the corresponding signed sum over all degree-constrained subgraphs. Every such graph splits uniquely by the partition into connected components, and the weight is multiplicative over the components. This is exactly the ordinary moment–cumulant partition relation, so its connected contribution is the cumulant. No graph restriction or asymptotic is needed.

**Two signed ports.** Set r=1 at the endpoints a,b and r=2 at every other selected vertex. A connected graph with these degrees is a spanning path with endpoints a,b. Thus with k=|S|,
```
κ(Z_a,Z_b,(Z_v²−d_v)_(v∈S\{a,b})) =
    (−1)^(k−1) 2^(k−2) · #{Hamilton paths from a to b in G[S]}.
```
Paths are not counted twice by reversal since the endpoints are specified. In a tree the cumulant certifies that the chosen label set is exactly the unique a–b path. With degree two at *all* sites, the result is the cycle cumulant. At degree four and above it can see connected subgraphs with internal joins, such as two cycles meeting at a vertex.

**Exact loss from forgetting signs.** If signed Z is kept only on a marked set U, symmetrize the polynomial in t_v independently for v∉U. The resulting polynomial enumerates edge subsets with all odd degree vertices in U, by their entire labeled degree vectors and the sign (−1)^|F|. This polynomial and the known degrees determine the joint law of the mixed reads, not just some moments: K_r spans the one-site polynomial functions (it has degree r and leading coefficient 1/r! in Z), and the even K_r span the functions of |Z|. The degrees can themselves be read as E Z_v². Conversely the mixed law determines the polynomial. With U empty this is exactly the marked Eulerian degree enumerator. For example all different cyclic orders of a chordless cycle on the same labels have the same even law, since its only Eulerian edge subsets are empty and full; marking two sites permits path probes on proper subsets that can distinguish those orders. This states what the law forgets without treating a cycle's unordered vertex set as a recovered adjacency matrix.

## Exact replay

6,205 degree/subset checks against direct fair-orientation averaging and explicit subgraph counts. Includes all simple labeled graphs through four vertices as well as a degree-four cycle bouquet and K₅.

```js
function pc(x){let a=0;for(;x;x&=x-1)a++;return a}
let checked=0;
function trial(n,E){
 const m=E.length,M=1<<m,N=1<<n,inc=Array.from({length:n},()=>[]);
 E.forEach(([a,b],i)=>{inc[a].push([i,1]);inc[b].push([i,-1])});
 let values=[];
 for(let F=0;F<M;F++){
  const a=inc.map(row=>{
   let p=[1];
   for(const [j,s] of row){
    let b=p.concat(0),z=(F>>j&1)?-s:s;
    for(let k=1;k<b.length;k++)b[k]+=z*p[k-1];
    p=b;
   }
   return p;
  });
  values.push(a);
 }
 let connected=Array.from({length:N},()=>new Map());
 for(let F=1;F<M;F++){
  let d=Array(n).fill(0),V=0;E.forEach(([a,b],i)=>{if(F>>i&1){d[a]++;d[b]++;V|=1<<a|1<<b}});
  let W=V&-V,old=0;while(W!==old){old=W;E.forEach(([a,b],i)=>{if((F>>i&1)&&(W&((1<<a)|(1<<b))))W|=1<<a|1<<b})}
  if(W!==V)continue;
  const h=d.join();connected[V].set(h,(connected[V].get(h)??0)+((-1)**pc(F)));
 }
 let d=Array(n).fill(0);
 function test(j,S){
  if(j<n){for(let k=0;k<=inc[j].length;k++){d[j]=k;test(j+1,S|(k?1<<j:0))}return}
  if(pc(S)<2)return;
  const mom=new Int32Array(N),cum=new Int32Array(N);mom[0]=1;
  for(let s=S;s;s=(s-1)&S){
   let z=0;for(let a of values){let p=1;for(let i=0;i<n;i++)if(s>>i&1)p*=a[i][d[i]];z+=p}
   if(z%M)throw Error("expected integer");mom[s]=z/M;
  }
  for(let s=1;s<=S;s++)if((s&S)===s){
   let z=mom[s],l=s&-s;
   for(let t=(s-1)&s;t;t=(t-1)&s)if(t&l)z-=cum[t]*mom[s^t];
   cum[s]=z;
  }
  if((connected[S].get(d.join())??0)!==cum[S])throw Error("cumulant");
  checked++;
 }
 test(0,0);
}
for(let n=2;n<=4;n++){
 const all=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)all.push([i,j]);
 for(let s=0;s<1<<all.length;s++)trial(n,all.filter((e,i)=>s>>i&1));
}
trial(5,[[0,1],[0,2],[0,3],[0,4],[1,2],[3,4]]); // connected 4-valent bouquet
trial(5,[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]]);
console.log(checked);
```
