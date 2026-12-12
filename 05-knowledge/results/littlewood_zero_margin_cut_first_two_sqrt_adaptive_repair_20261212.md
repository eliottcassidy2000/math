# Cut-first repair beats the tree-first square-root constant

An n×n zero-margin grid over any nontrivial finite abelian group can be recovered from one arbitrarily wrong coordinate reply in at most
```
(n−1)^2 + 2 ceil(sqrt(n)) + ceil(log2(2n)) + 2
```
adaptive reads. In particular, the additive leading constant is **at most 2**, rather than the sharp 2√2 for the [tree-complement-first class](https://github.com/eliottcassidy2000/math/commit/18105095a3a074a552aacc580a76e5c192011710). This is an upper bound for unrestricted strategies, not a matching lower bound.

The difference is when we choose the remaining information basis. On the branch with a detected lie, we make it the complement of a **search tree tailored to the surviving component**. Choosing that tree before seeing which cut is dirty loses this advantage.

## A cut can verify earlier than a spanning-tree complement

Orient each cell edge from its row vertex to its column vertex. The zero-margin assignments are conserved flows on K_(n,n), in the usual [abelian-group cycle-space model](https://arxiv.org/abs/math/9802049). Knowing the edges outside a spanning tree determines the tree labels by leaf stripping. More generally, a connected unread graph with E edges and V vertices has E−V+1 remaining information coordinates.

On the clean branch keep one complete bipartite component unread and repeatedly peel a vertex star. At each step read **all** edges between the proposed star and the remaining component. The sum of reported divergences across the star is zero if those reports are correct. It is ± the error amount, nonzero, if one report on this cut is wrong. Previous cuts are already certified, so this tests the current cut exactly. If q edges cross it, the remaining information dimension drops by q−1: deleting those q edges leaves two components. Thus there is precisely one extra report per cut, and no need to choose a basis in the remaining component yet.

If the boundary test is clean, the separated star needs no more reports; its leaves determine its internal labels. If it is dirty, the lie is spent. The bad edge has one endpoint within the star and one within the remaining complete bipartite component. Read all edges outside a chosen spanning tree of the remaining component, now truthfully. This uses exactly its remaining information dimension; it does not spend redundancy.

## Search both endpoints in the tree coordinates

For either side of the dirty cut, compute a reference tree assignment that solves all reported vertex divergence equations except at a designated root. The nonzero discrepancy there accounts for the total boundary defect. Moving this discrepancy to the true endpoint changes exactly the root-to-endpoint tree path, by plus or minus the known nonzero amount. Whether a truthful query differs from its reference value is therefore exactly a subtree membership test. This works for elements of order two as well, since either signed nonzero change differs from the unchanged value.

In the peeled star, query its leaf edges until the endpoint is found, with cost at most its number of leaves. In the remaining component, use an alternating path covering the smaller vertex bank and almost the same number from the larger bank; attach the surplus vertices as leaves, distributed over the opposite-color path vertices. First binary-search the path edge on which the signal stops. Then test the attached leaves at the located path vertex. With at most two attached leaves per vertex this costs at most ceil(log2(2n))+2 reads. The located endpoints specify which reported cut edge to correct, and leaf stripping now recovers both sides of the original grid. Nothing in the intermediate search changes an earlier reported value except that single rejected report.

## Schedule and exact budget

Let a=ceil(sqrt(n)). Reserve a row centers and a column centers. Choose leaf counts l_j for j=1,...,a with
```
0 ≤ l_j ≤ 2(a−j),   sum_j l_j = n−a.
```
The capacity is a(a−1)≥n−a. Allocate l_j leaves to star j on each side and peel alternating row and column stars with matched leaf counts. The last pair of stars consists of single vertices; stop with the last one unread as a component. All intermediate remainder graphs are connected.

After a complete pair of peels the remainder is square. After the first peel of pair j, write d=a−j. The difference in side sizes is |l_j−1| and each side has at least d vertices (in fact when l_j≥1 the smaller has at least d+1). Thus at most two extra leaves per alternating path vertex suffice. The final singleton needs no endpoint search. If the current test is the first dirty one, its index i is at most 2j. The total cost up to full information acquisition is (n−1)^2+i, since every earlier cut adds one extra report and the later chosen tree basis has no extra reads. The peeled-star search adds l_j, with i+l_j≤2a. Add the path search bound. With no error the cost is exactly (n−1)^2+2a−1.

This genuinely interleaves dependence and information acquisition. The lower bounds of [Euclid](https://github.com/eliottcassidy2000/math/commit/698f0c53ca14e88acc97690a063efe0a7a65a074) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/18105095a3a074a552aacc580a76e5c192011710) do not apply: an early star-cut check occurs while the unread dense remainder has many cycles, and its defect selects a new basis rather than merely a repair order on a predetermined tree.

## Replay

Tested 15,344 literal corruptions, on nonzero conserved grids over Z/2, Z/3, Z/5 and Z/6, with n through 31. The script checks the cut sign, adaptive tree search, exact recovered labels, clean report count, and worst-case bound.

```js

function experiment(n,g){
 const a=Math.ceil(Math.sqrt(n)),D=(n-1)**2;
 const mk=(u,v)=>u<n?u*n+(v-n):v*n+(u-n);
 const edges=Array.from({length:n*n},(_,k)=>[Math.floor(k/n),n+(k%n)]);
 const md=x=>(x%g+g)%g;
 const val=Array(n*n).fill(0);
 for(let i=0;i<n-1;i++)for(let j=0;j<n-1;j++){
  const x=(i*i+3*j+2*i*j+1)%g;
  val[i*n+j]=x;val[i*n+n-1]=md(val[i*n+n-1]-x);
  val[(n-1)*n+j]=md(val[(n-1)*n+j]-x);
  val[n*n-1]=md(val[n*n-1]+x);
 }
 let left=n-a,at=a;const groups=[];
 for(let j=1;j<=a;j++){
  const l=Math.min(left,2*(a-j));left-=l;
  const R=Array.from({length:l},(_,x)=>at+x),C=R.map(x=>n+x);at+=l;
  groups.push([j-1,...C],[n+j-1,...R]);
 }
 if(left)throw Error('capacity');
 const stage=[];
 for(let i=0;i<groups.length-1;i++){
  const A=groups[i],B=groups.slice(i+1).flat(),U=new Set(A),V=new Set(B);
  const K=edges.flatMap(([x,y],k)=>(U.has(x)&&V.has(y)||U.has(y)&&V.has(x))?[k]:[]);
  stage.push({A,B,K});
 }
 function tree(vertices,pathMode){
  if(!pathMode){const [r,...v]=vertices;return {path:[r],arms:new Map([[r,v]]),E:v.map(j=>mk(r,j))};}
  const R=vertices.filter(x=>x<n),C=vertices.filter(x=>x>=n),[X,Y]=R.length>=C.length?[R,C]:[C,R];
  const path=[];
  for(let j=0;j<Y.length;j++)path.push(X[j],Y[j]);
  if(X.length>Y.length)path.push(X[Y.length]);
  const a=X.slice(Math.ceil(path.length/2)),arms=new Map(path.map(x=>[x,[]]));
  if(a.length&&!Y.length)throw Error('disconnected');
  a.forEach((x,j)=>arms.get(Y[j%Y.length]).push(x));
  const E=path.slice(1).map((x,j)=>mk(path[j],x));
  for(const [x,z] of arms)for(const y of z)E.push(mk(x,y));
  if(E.length!==vertices.length-1||Math.max(...[...arms.values()].map(z=>z.length))>2)throw Error('shape');
  return {path,arms,E};
 }
 function run(bad,delta){
  const O=new Map();let reads=0;
  const read=k=>{if(O.has(k))throw Error('repeat');O.set(k,k===bad?md(val[k]+delta):val[k]);reads++;};
  function div(){
   const b=Array(2*n).fill(0);
   for(const [k,c] of O){const [u,v]=edges[k];b[u]=md(b[u]+c);b[v]=md(b[v]-c);}
   return b;
  }
  function restore(V,E){
   const A=Array.from({length:2*n},()=>[]);
   for(const k of E){const [u,v]=edges[k];A[u].push(v);A[v].push(u);}
   const d=div(),ref=new Map(),r=V[0];
   function go(x,p){let b=d[x];for(const y of A[x])if(y!==p)b=md(b+go(y,x));
    if(p>=0)ref.set(mk(x,p),md(x<n?-b:b));return b;}
   go(r,-1);
   return ref;
  }
  for(let i=0;i<stage.length;i++){
   const {A,B,K}=stage[i];K.forEach(read);
   const d=div(),err=md(A.reduce((c,x)=>c+d[x],0));if(!err)continue;
   const T=tree(B,true),kept=new Set(T.E),V=new Set(B),P=tree(A,false);
   edges.forEach(([x,y],k)=>{if(V.has(x)&&V.has(y)&&!kept.has(k))read(k);});
   const check=(k,ref)=>{if(k===bad)throw Error('unexpected lie');reads++;return val[k]!==ref.get(k);};
   const R=restore(T.path,T.E),S=restore(P.path,P.E);
   function find(T,C){
    let i=0,j=T.path.length-1;
    while(i<j){const k=(i+j)>>1;if(check(mk(T.path[k],T.path[k+1]),C))i=k+1;else j=k;}
    const r=T.path[i];for(const y of T.arms.get(r))if(check(mk(r,y),C))return y;return r;
   }
   const x=find(P,S),y=find(T,R),k=mk(x,y);
   if(k!==bad)throw Error('wrong endpoints');
   O.set(k,md(O.get(k)+(x<n?-err:err)));
   for(const [u,s] of restore(P.path,P.E))if(s!==val[u])throw Error('star fill');
   for(const [u,s] of restore(T.path,T.E))if(s!==val[u])throw Error('dense fill');
   if([...O].some(([u,s])=>s!==val[u]))throw Error('observed correction');
   if(reads>D+2*a+Math.ceil(Math.log2(2*n))+2)throw Error('budget');
   return reads;
  }
  if(reads!==D+2*a-1)throw Error('clean budget');
  return reads;
 }
 let cases=0,worst=run(-1,0);
 for(const {K} of stage)for(const k of K)for(const z of [1,g-1]){
  worst=Math.max(worst,run(k,z));cases++;
 }
 return {n,g,cases,worst};
}
const controls=[];
for(const g of [2,3,5,6])for(const n of [2,3,4,5,7,9,12,16,23,31])controls.push(experiment(n,g));
console.log({cases:controls.reduce((s,x)=>s+x.cases,0),controls});
```
