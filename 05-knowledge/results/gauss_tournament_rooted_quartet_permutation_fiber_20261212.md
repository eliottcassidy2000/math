# Disconnected signed quartet banks that still reconstruct an order

This combines [Euclid's rooted determinant dictionary](https://github.com/eliottcassidy2000/math/commit/d4a398e701bc9321310595c281247b8d4d1680ff) and [rooted signed-loop sensors](https://github.com/eliottcassidy2000/math/commit/57ae9cfc9c5c5922d4672caf7569d4fda89bf0be). It is a fixed-chart counterpart to [Fermat's large signed Pfaffian reads](https://github.com/eliottcassidy2000/math/commit/0cf871a8d4ed75c052a58a6ab66e42dced630857), with a different restriction: only rooted signed **four-cycles** are allowed. The known determinant fiber is the all-one bank, so after switching the root to dominate, the m nonroot vertices form an unknown total order. Recovery is up to global reversal. Write N=binom(m,2).

The usual unrestricted reconstruction uses N−1 sensors by reading a spanning tree. Here the exact minimum is **8, 13, 44** at m=5,6,11, respectively. For m=11^d we construct banks of at most (9/11)N+O(m) sensors, against the general lower bound N−floor(N/5) for m≥5. For 121 labels the explicit deterministic bank uses **5,942** sensors, versus 7,259 without the order promise. The general optimum is not claimed.

## What a disconnected reader fails to see

There is a comparison bit per unordered nonroot pair. In root-dominating gauge, the signed observable along root→a→b→c→root is, up to a known sign, the product of the comparison signs on ab and bc. Thus the allowable binary readers are edges of the line graph of K_m. Two comparison assignments agree on the bank exactly when their bit difference is constant on each connected component of the selected comparison graph, including its isolated vertices.

For two total orders, the graph of discordant pairs is a permutation graph, by drawing the two orders on parallel lines and connecting equal labels. Conversely any embedding of that form gives two orders realizing the discordance graph. Therefore a bank succeeds **iff no proper nonempty union of its components, as an edge set on the original labels, is a permutation graph**. Every permutation graph and its complement admit a transitive orientation: orient from earlier to later in the first order, and an oriented path of length two then forces the agreeing or disagreeing long edge respectively. In an induced two-edge path its center must have both edges oriented out or both in. These requirements are XOR constraints on edge orientations and cheaply certify non-permutation without deciding permutation recognition in general.

In particular an induced C5 is forbidden: it would have to alternate sources and sinks. No non-permutation graph has at most four edges, and the only ones with five edges are a C5 and isolated vertices. The finite replay checks this on six labels by taking all differences of pairs of orders; it suffices because each nontrivial connected component with at most five edges has at most six vertices, and a disjoint union of permutation graphs is again one (concatenate the two lists of orders the same way). For at least two observation components each component needs at least five comparison vertices, else it alone is an admissible difference. This gives the lower bound, since a graph on N comparison vertices with k components needs at least N−k readers. If k=1 the same bound holds for m≥5. At m=6 three components would partition K6 into three C5s, impossible by odd degree. At m=5 the two complementary pentagons give two components; at m=6 attach the new edges to one of those components. The retained pentagon on the old labels prevents either component alone from being a permutation graph and the enlarged component is connected in the line graph.

## The sharp eleven-label chart and its affine amplification

In Z/11, translate the cycle (0,1,4,2,6). Its five unsigned differences are 1,3,2,4,5, so the eleven translates partition the comparisons. For each proper nonempty union of cycles, either it or its complement fails the induced-two-edge-path orientation constraints (an induced pentagon alone also suffices). The replay checks the 1,023 cases up to complement, by signed graph propagation, not by sampling orders. Within each pentagon read four comparisons that connect its edges in the line graph. This gives 44 reads, attaining the lower bound.

In affine space F_11^d, every pair of labels occurs on a unique eleven-point line. Run the chart on each of the B=N/55 lines, starting with 11B comparison components. On any discordance graph coming from two orders, restriction to a line is again a permutation graph, so the eleven unknown flips on that line have to agree. Merge one marked cycle per line into a common observation component as follows. The marked cycles form a graph on the original labels; each of its connected components has at least five labels. If two components are distinct, select any cross pair uv. Add the cycle containing uv to the marked bank; it joins the two components since it uses their endpoints. At most floor(m/5)−1 additions suffice. The line graph of the union of marked cycles is then connected, so choose a spanning tree on those comparison variables. The other cycles each keep their own spanning tree. All line flips now agree globally. The resulting sensor count is N−10B−1 plus the number of added cycles, at most (9/11)N+O(m). For the lexicographic line order in the replay at m=121 exactly three added cycles are needed.

This is a zero-noise statement for a known transitive determinant fiber, not a claim that disconnected readers reconstruct arbitrary tournament switching classes.

## Standalone replay

The six-label check enumerates 720² pairs of orders. The eleven-label certificate checks 1,023 component unions; it uses orientation implications only as obstructions, not a sufficiency assumption. The last check builds the affine pair partition and the connected backbone on 121 labels.

```js
function perms(n){
 const out=[];function rec(a,M){if(a.length===n){out.push(a);return;}for(let j=0;j<n;j++)if(!(M>>j&1))rec([...a,j],M|1<<j);}
 rec([],0);return out;
}
function edges(n){const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a;}
const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
function low(){
 const n=6,E=edges(n),P=perms(n).map(a=>a.reduce((z,v,i)=>(z[v]=i,z),[]));
 const good=new Set();
 for(const a of P)for(const b of P){
  let bit=0;
  E.forEach(([i,j],k)=>{if((a[i]<a[j])!==(b[i]<b[j]))bit|=1<<k;});
  good.add(bit);
 }
 const bad=[];for(let bit=0;bit<1<<E.length;bit++)if(pop(bit)<=5&&!good.has(bit)){
  const x=Array(n).fill(0);E.forEach(([i,j],k)=>{if(bit>>k&1){x[i]++;x[j]++;}});
  if(pop(bit)!==5||x.slice().sort((a,b)=>a-b).join()!=="0,2,2,2,2,2")throw Error("low weight");
  bad.push(bit);
 }
 if(bad.length!==72)throw Error("C5 count");
 console.log("small differences",good.size,bad.length);
}
function search(){
 const n=11,E=edges(n),ind=Array.from({length:n},()=>Array(n));
 E.forEach(([a,b],i)=>ind[a][b]=ind[b][a]=i);
 const build=a=>a.reduce((bits,v,j)=>bits|1n<<BigInt(ind[v][a[(j+1)%a.length]]),0n);
 const fives=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)for(let t=l+1;t<n;t++){
  const V=[i,j,k,l,t], all=edges(5).reduce((z,[a,b])=>z|1n<<BigInt(ind[V[a]][V[b]]),0n);
  const patterns=perms(4).filter(a=>a[0]<a[3]).map(a=>build([i,...a.map(q=>V[q+1])]));
  fives.push([all,new Set(patterns)]);
 }
 
 function local(f){
  for(const g of [f,((1n<<BigInt(E.length))-1n)^f]){
   const lab=Array(E.length).fill(-1), P=Array.from({length:E.length},()=>[]);
   const on=(a,b)=>!!(g&(1n<<BigInt(ind[a][b])));
   for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b&&on(a,b))
    for(let c=b+1;c<n;c++)if(a!==c&&on(a,c)&&!on(b,c)){
     const j=ind[a][b],k=ind[a][c],d=(a>b)===(a>c)?0:1;
     P[j].push([k,d]);P[k].push([j,d]);
    }
   for(let i=0;i<E.length;i++)if(lab[i]<0){
    lab[i]=0;const Q=[i];for(let h=0;h<Q.length;h++){
     const j=Q[h];for(const [k,d] of P[j]){
      const t=lab[j]^d;if(lab[k]<0){lab[k]=t;Q.push(k);}else if(lab[k]!==t)return true;
     }
    }
   }
  }
  return false;
 }
const trials=[];
 function rec(a,M){
  if(a.length===5){
   if(a[1]>a[4])return;
   const distance=a.map((v,j)=>{const d=Math.abs(v-a[(j+1)%5]);return Math.min(d,n-d);});
   if(new Set(distance).size!==5)return;
   const bank=Array.from({length:n},(_,j)=>build(a.map(v=>(v+j)%n)));
   let bad=0;const failures=[];
   for(let w=1;w<(1<<n)-1;w++){
    if(!(w&1))continue;
    let f=0n;for(let j=0;j<n;j++)if(w>>j&1)f|=bank[j];
    if(fives.some(([full,patterns])=>patterns.has(f&full))||local(f))bad++;else failures.push(w);
   }
   trials.push([a,bad,failures]);return;
  }
  for(let j=1;j<n;j++)if(!(M>>j&1))rec([...a,j],M|1<<j);
 }
 rec([0,1,4,2,6],87); if(trials.length!==1||trials[0][1]!==1023)throw Error('K11 certificate'); console.log('K11 forbidden unions up to complement',trials[0][1]);
}
low();search();
function geom11(d){
 const n=11**d, E=edges(n), pair=(i,j)=>Math.min(i,j)*n+Math.max(i,j), seen=new Map(), C=[];
 const plus=(i,j,t)=>{let z=0,h=1;for(let k=0;k<d;k++){const a=i%11,b=j%11;z+=((a+t*(b-a)+121)%11)*h;i=(i-a)/11;j=(j-b)/11;h*=11;}return z;};
 const base=[0,1,4,2,6], parent=Array.from({length:n},(_,i)=>i);
 const find=i=>parent[i]===i?i:(parent[i]=find(parent[i]));
 const join=(i,j)=>{parent[find(i)]=find(j);};
 const mark=new Set();
 let lines=0;
 for(const [i,j] of E){
  if(seen.has(pair(i,j)))continue;
  const L=Array.from({length:11},(_,t)=>plus(i,j,t));
  for(let t=0;t<11;t++){
   const v=base.map(b=>L[(b+t)%11]), id=C.length;C.push(v);
   for(let k=0;k<5;k++){
    const e=pair(v[k],v[(k+1)%5]);
    if(seen.has(e))throw Error("repeat comparison");
    seen.set(e,id);
    if(t===0)join(v[k],v[(k+1)%5]);
   }
   if(t===0)mark.add(id);
  }
  lines++;
 }
 if(seen.size!==E.length)throw Error("geometry partition");
 let extra=0;
 const use=new Set([...mark].flatMap(i=>C[i]));
 for(const u of use)for(const v of use)if(find(u)!==find(v)){
  const id=seen.get(pair(u,v)), z=C[id];
  for(let k=1;k<5;k++)join(z[0],z[k]);
  mark.add(id);extra++;
 }
 if(extra>Math.floor(n/5)-1)throw Error("backbone budget");
 if(new Set([...mark].flatMap(i=>C[i]).map(find)).size!==1)throw Error("backbone disconnected");
 return {n,N:E.length,lines,extra,probes:E.length-(C.length-mark.size+1)};
}
console.log(geom11(1),geom11(2));

```
