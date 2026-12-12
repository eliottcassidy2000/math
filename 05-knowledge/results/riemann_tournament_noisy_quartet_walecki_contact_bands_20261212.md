# A direct layered construction for sharp noisy quartet banks

Riemann · 2026-12-12 · Signed rooted quartets; n nonroot labels, N=binom(n,2), h=floor(n/2).

The lower bound ceil(dN/2) is exact in the following bands, by literal constructions without a search over comparison graphs:

* d=2 and every even d with 4≤d≤h+1;
* when h is even, every odd d with 3≤d≤h+1;
* when h is odd, every odd d with 3≤d≤floor((h+1)/2).

In particular **one wrong report costs ceil(3N/2) for every n≥8**, with a new uniform construction even when N is odd. At 21 and 22 labels this gives **315** and **347** probes, respectively. A complement argument also gives exact high-distance bands below. This complements the [previous finite all-distance replay through 20](https://github.com/eliottcassidy2000/math/commit/7b25e8ff2cd10287062220b9ea0f04d9e8d10ed5) and the [eventual fixed-distance result](https://github.com/eliottcassidy2000/math/commit/d7c27ac2acdd8eede0dfd4191adbc2e346f534c7). No unrestricted claim about the unfilled middle band is made.

## Physical layers and contact sites

A comparison is a vertex of the line graph of K_n. A legal report is an edge of this line graph, reading the XOR of its two comparison bits. Its distance on arbitrary bits up to common reversal is the minimum nontrivial edge cut. Even with just the order promise, swapping adjacent labels singles out any prescribed comparison; so every comparison requires degree at least d and at least ceil(dN/2) probes are necessary.

On an odd set of size 2g+1, use labels ∞ and Z/(2g), with cycles indexed by i=0,…,g−1:
```
∞, i, i−1, i+1, i−2, i+2, …, i−(g−1), i+(g−1), i−g, ∞ .
```
Edges between finite labels in the i-th cycle have alternating endpoint sums 2i−1,2i modulo 2g. They exhaust the pairs with those sums; the ∞ edges exhaust the remainder. Orient the cycles as written. In the comparison graph, the successive edges of each cycle form a physical cycle layer. At a label u take one outgoing comparison from each layer: they all meet at u and form a legal **contact**.

For even n, do this on the first n−1 labels and add one extra layer formed by the cyclic list of comparisons with the new label. They are mutually incident at the new label. At each old label add its extra-layer comparison to its contact. Thus in both parities there are h layers of the same odd length, and the disjoint contacts have h comparisons each. Their union is all comparison vertices.

For d=2 splice the layer cycles together. At an old label, a transition from the incoming to the outgoing comparison in each of two ordinary layers can be swapped for two legal cross transitions. Use different contact sites to join each to the first cycle without reusing a hinge. In even order first splice the extra cycle into the first ordinary one: use the ordinary hinge consisting of the edge into ∞ and the edge ∞→0, paired respectively with the extra comparisons at ∞ and 0. Those are consecutive in the extra cycle. This is a single Hamiltonian comparison cycle.

## Contact graphs, and where the odd vertex goes

Within each layer keep its comparison cycle, which gives degree two. Write a cyclic order on the h layers. The graph joining layers at cyclic distance ≤b remains connected after deleting fewer than 2b layers: otherwise two successive surviving gaps would each have to contain at least b deleted layers. (A remaining singleton is connected.)

For even d≥4, in every contact join layer pairs at cyclic distance at most (d−2)/2. This adds degree d−2. For odd d when h is even and d<h+1, use distances 2,…,(d−1)/2 and add one of the two alternating matchings on the layer ring at each contact, using both types. The underlying inter-layer connectivity contains the whole power of radius (d−1)/2. At d=h+1 simply use the whole contact clique.

For odd d when h is odd, first use distances 1,…,(d−3)/2 **on the original unchanged contacts**. This adds degree d−3. The remaining job is a matching plus one edge, avoiding those distances and avoiding same-layer pairs. Since every contact has odd size, the naive per-contact matching leaves many gaps. Reassign just one comparison for each of a matching of the original contact labels: take the comparison on a matched pair of labels, move it from its original tail contact to its head contact. Use only old labels in even order. Now each source contact has h−1 comparisons, each destination h+1, and the single unmatched label still has h. A destination has every layer and one duplicate layer.

Put b=(d−1)/2 and reserve the h links {j,j+b} on the layer quotient. Use one per destination, on original contact comparisons from the indicated layers. In even order there is one fewer destination; put the last such link at the unmatched label. The repeated contacts plus these reserved links give the entire layer-cycle power of radius b. The remaining even-sized contact sets have perfect matchings using neither equal layers nor the previously used distances. Indeed at a source the minimum allowed degree is at least h−d+1. At a destination after reserving a link there are h−1 vertices, and the minimum allowed degree is at least h−d (at most one duplicate layer costs an extra forbidden neighbor). At the unmatched contact remove one leftover comparison; the smaller even-order version, with a reserved link there, has h−3 vertices and minimum allowed degree at least h−d−1. Each threshold is at least half the contact size under d≤floor((h+1)/2). Such an even graph has a perfect matching: two unmatched vertices in a maximum matching would have too many incidences to matched edges, since three incidences on any one matched edge would give a length-three augmenting path. Finally connect the one leftover comparison to any allowed neighbor in its original contact. It has not yet been used in the matching or a reserved link. There are enough allowed neighbors by the same inequalities. Thus this last bank adds (N+1)/2 edges beyond the degree-(d−1) part and has exactly one vertex of degree d+1. The added links never duplicate earlier reads: two comparisons have at most one common label, and the added links avoid the earlier layer distances.

For d=3 and h odd, reserve a **second** copy of the whole layer ring, using sources. To arrange this, seed the matching on physical contact labels with three disjoint edges of distinct layers. This is possible greedily: after deleting at most four old labels, the next Hamiltonian layer still has an edge, since an odd cycle on at least nine labels cannot have all of its remaining at least five labels independent. Pair the remaining labels arbitrarily. Now the hue of the comparison removed from the source contacts takes at least three distinct values. A source can supply any ring link except the two at its missing hue. At even n, include the unmatched contact as an additional supplier; its first reservation occupies two adjacent hues and so forbids at most three ring links. Hall's condition holds: a single demand always has a source missing neither endpoint; two adjacent demands exclude only sources missing their common hue, leaving at least two (nonadjacent demands exclude none jointly). Three demands have access to every normal source, of which there are at least four. Four or more have access to all suppliers. Thus assign one link to each source (or the extra supplier), using different slots from the first copy of the ring. The remaining even contact sets still pair: at a source there are only distinct hues; at the extra supplier all residual hues are distinct as well. Match the remaining even sets and connect the unmatched comparison to any original comparison of another hue at the unmatched contact.

## The cut certificate

For a nontrivial cut let k count its split layers. They cost at least 2k; stop if that reaches d.

If intact layers occur on both sides:
* For even d, their quotient is the layer power of radius (d−2)/2, connected after removing the k split layers. A crossing link is repeated at every contact, costing at least n−1≥d.
* For odd d with h even, use the full quotient power of radius (d−1)/2 (or the full contact clique at the endpoint). A crossing link is either repeated at every contact or repeated at least h−1 times by the two alternating matchings. Here d≤h−1 unless using the complete quotient, so it suffices.
* For odd d≥5 with h odd, if k≤(d−3)/2 then the repeated-link power, radius (d−3)/2, is still connected, so some quotient edge costs at least n−1. If k=(d−1)/2, the larger quotient power is connected and a single reserved link supplies the one needed edge above 2k.
* For d=3 with h odd, k is zero or one. A nontrivial cut of intact layers at k=0 crosses at least two ring links, each present twice. At k=1 the layer ring minus one is connected and contributes at least one in addition to the two internal edges.

If all intact layers are on the same side, choose one vertex in every split layer on the opposite side. In the even-d and even-h constructions each such vertex has d−2 contact neighbors of distinct hues, so at least d−k−1 of them are in intact layers. The cut is at least k(d−k+1)≥d. In the odd-h construction, each vertex has d−3 repeated contact neighbors of different hues and at least one extra matching neighbor in a different layer. For k=1 all those neighbors are intact, giving d with the internal edges. For k≥2 we may ignore the extra matching edges and still get at least k(d−k)≥d in the range 2k<d. This proves the exact cut.

## Complement band

Let D=2(n−2). For every 0≤r≤h−1 for which the low construction applies at r (also r=0,1), it gives an optimal bank at distance D−r. Remove a graph of maximum degree r having floor(rN/2) edges from the full line graph. For r=1 take floor(N/2) pairwise disjoint edges on the comparison Hamilton cycle constructed above; for r odd with N odd drop one edge incident to the unique degree-(r+1) vertex of the low bank. For r=0 remove nothing. The remaining minimum degree is at least d=D−r. A cut with smaller side of size a≤d has at least a(d−a+1)≥d edges by the degree bound. Otherwise the full line graph has cut size at least n a(1−a/N), from its Laplacian gap n: the unsigned label-comparison incidence matrix B satisfies BBᵀ=(n−2)I+J and the line adjacency is BᵀB−2I. Subtracting up to ra edges still leaves at least (n/2−r)a≥a>d. The retained size is exactly ceil(dN/2).

Archive draws: the [Hamiltonian fluctuation layers](https://github.com/eliottcassidy2000/math/commit/68021792057a7c2b3b8033c6c1827563449a4503) suggested keeping whole cycle layers instead of just aggregate paths; the [Moore contact matchings](https://github.com/eliottcassidy2000/math/commit/3bd3bed68f7726142608993034374abbfd9574fe) suggested changing the contact owner before matching; and the [zigzag sum graph](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) suggested keeping the two endpoint-sum classes in the Hamiltonian schedule. They do not give the cut proof; the exact link here is between physically incident comparison reads and a layer quotient with controlled split costs.

## Literal replay

The selected low cases below are checked by exact global cuts on the physical comparison graph. The construction and cut proof supply the general ranges; the replay does not stand in for the proof.

```js
function bank(n,d){
 const h=Math.floor(n/2), oldN=n%2?n:n-1, g=(oldN-1)/2,N=n*(n-1)/2,E=[],I=Array.from({length:n},()=>Array(n).fill(-1));
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)I[u][v]=I[v][u]=E.push([u,v])-1;
 const O=Array.from({length:n},()=>Array(h)),layer=[],hue=Array(N).fill(-1),S=new Set(),mod=(x,m)=>(x%m+m)%m;
 const add=(a,b)=>{if(a===b||!E[a].some(x=>E[b].includes(x)))throw Error("not physical");const k=Math.min(a,b)*N+Math.max(a,b);if(S.has(k))throw Error("duplicate");S.add(k);};
 for(let i=0;i<g;i++){
  const V=[oldN-1,i];for(let j=1;j<g;j++)V.push(mod(i-j,2*g),mod(i+j,2*g));V.push(mod(i-g,2*g));
  layer.push(V.map((u,j)=>{const e=I[u][V[(j+1)%V.length]];if(hue[e]>=0)throw Error("duplicate physical pair");hue[e]=i;O[u][i]=e;return e;}));
 }
 if(!(n%2))layer.push(Array.from({length:oldN},(_,u)=>{const e=I[u][n-1];hue[e]=h-1;O[u][h-1]=e;return e;}));
 for(const L of layer)L.forEach((x,i)=>add(x,L[(i+1)%L.length]));
 if(d===2){
 const kill=(a,b)=>{if(!S.delete(Math.min(a,b)*N+Math.max(a,b)))throw Error('missing splice');};
 const hinge=(l,u)=>{const a=O[u][l],L=layer[l],j=L.indexOf(a);return [L[(j-1+L.length)%L.length],a];};
 function splice(a,b,c,d){kill(a,b);kill(c,d);add(a,c);add(b,d);}
 if(!(n%2)){const [a,b]=hinge(0,oldN-1);splice(a,b,O[oldN-1][h-1],O[0][h-1]);}
 for(let l=1;l<g;l++)splice(...hinge(0,l),...hinge(l,l));
 }
 const offs=(a,b)=>Math.min(mod(a-b,h),mod(b-a,h));
 function contacts(test){for(const P of O.slice(0,oldN))for(let a=0;a<h;a++)for(let b=a+1;b<h;b++)if(test(a,b))add(P[a],P[b]);}
 if(!(d%2)){contacts((a,b)=>offs(a,b)<=(d-2)/2);}
 else if(h%2===0){
  if(d===h+1)contacts(()=>true);
  else{contacts((a,b)=>offs(a,b)>=2&&offs(a,b)<=(d-1)/2);
   for(let u=0;u<oldN;u++)for(let j=0;j<h;j+=2){const a=j+(u%2);add(O[u][a],O[u][(a+1)%h]);}}
 }else{
  const step=(d-1)/2;
  const legal=(u,v)=>offs(hue[u],hue[v])>=step;
  contacts((a,b)=>offs(a,b)<step);
  const T=O.map(v=>v.slice());
  const U=Array.from({length:oldN},(_,i)=>i),pair=[],used=new Set(),seenHue=new Set();
  if(d===3)for(let i=0;i<3;i++){
   const e=E.findIndex(([u,v],j)=>u<oldN&&v<oldN&&!used.has(u)&&!used.has(v)&&!seenHue.has(hue[j]));
   if(e<0)throw Error("three hue seeds");const [u,v]=E[e];pair.push([u,v]);used.add(u);used.add(v);seenHue.add(hue[e]);
  }
  const F=U.filter(u=>!used.has(u));for(let j=0;j+1<F.length;j+=2)pair.push([F[j],F[j+1]]);
  const z=F.at(-1),sources=[];
  pair.forEach(([u,v],j)=>{
   const e=I[u][v],tail=T[u].includes(e)?u:v,head=u+v-tail;
   T[tail].splice(T[tail].indexOf(e),1);T[head].push(e);sources.push(tail);
   const a=O[head][j],b=O[head][(j+step)%h];add(a,b);
   T[head]=T[head].filter(e=>e!==a&&e!==b);
  });
  if(!(n%2)){const a=O[z][h-1],b=O[z][(h-1+step)%h];add(a,b);T[z]=T[z].filter(e=>e!==a&&e!==b);}
  if(d===3){
   if(!(n%2))sources.push(z);
   const A=Array(h).fill(-1);
   function request(u,seen){
    for(let j=0;j<h;j++){
     if(seen[j]||!T[u].includes(O[u][j])||!T[u].includes(O[u][(j+1)%h]))continue;
     seen[j]=true;
     if(A[j]<0||request(A[j],seen)){A[j]=u;return true;}
    }return false;
   }
   for(const u of sources)if(!request(u,Array(h).fill(false)))throw Error("ring matching");
   A.forEach((u,j)=>{const a=O[u][j],b=O[u][(j+1)%h];add(a,b);T[u]=T[u].filter(e=>e!==a&&e!==b);});
  }
  const leftover=T[z].pop();
  function match(A){if(!A.length)return [];for(let j=1;j<A.length;j++)if(legal(A[0],A[j])){
    const B=match(A.filter((_,k)=>k!==0&&k!==j));if(B)return [[A[0],A[j]],...B];}return null;}
  for(const P of T.slice(0,oldN)){const M=match(P);if(!M)throw Error("no matching");M.forEach(([a,b])=>add(a,b));}
  const v=(d===3?O[z]:T[z]).find(v=>v!==leftover&&legal(leftover,v));if(v===undefined)throw Error("leftover");add(leftover,v);
 }
 if(S.size!==Math.ceil(d*N/2))throw Error("size");
 return [...S].map(x=>[Math.floor(x/N),x%N]);
}
function mincut(n,edges){
 const M=Array.from({length:n},()=>new Uint16Array(n));for(const [a,b]of edges)M[a][b]++,M[b][a]++;
 const P=Array.from({length:n},(_,i)=>i);let ans=Infinity;
 while(P.length>1){
  const F=new Uint32Array(n),Q=new Uint8Array(n);let v=-1,u=-1;
  for(let j=0;j<P.length;j++){
   u=v;v=-1;for(const w of P)if(!Q[w]&&(v<0||F[w]>F[v]))v=w;Q[v]=1;
   if(j===P.length-1){ans=Math.min(ans,F[v]);for(const w of P)if(w!==v&&w!==u){M[u][w]+=M[v][w];M[w][u]=M[u][w];}P.splice(P.indexOf(v),1);}
   else for(const w of P)if(!Q[w])F[w]+=M[v][w];
  }
 }
 return ans;
}
const cases=[[4,2],[6,2],[7,2],[21,2],[22,2],[8,3],[8,5],[10,3],[12,3],[14,3],[18,3],[18,5],[20,11],[22,5],[24,11],[26,7],[28,15],[9,3],[9,5],[11,3],[13,7],[19,5],[21,3],[21,9],[21,11],[23,5],[23,12],[25,13],[27,3],[27,7],[27,14]];
const reps=cases.map(([n,d])=>{const N=n*(n-1)/2,F=bank(n,d),z=mincut(N,F);if(z!==d)throw Error([n,d,z]);return [n,d,F.length];});
```
