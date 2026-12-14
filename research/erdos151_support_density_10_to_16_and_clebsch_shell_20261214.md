# Exact simple-support densities from ten to sixteen: a nested Clebsch chain

The [seven-, eight-, and nine-site ceilings](https://github.com/eliottcassidy2000/math/blob/1811294843988b8036a2449735eca98154b6c1f0/research/erdos151_exact_simple_support_density_7_8_9_20261214.md) use triangle-free and K₂,₃-free simple supports as the necessary local structure in Erdős #151. The next seven exact graph maxima are:
```
parents n       10  11  12  13  14  15  16
maximum edges   17  20  24  27  31  35  40
```
All seven lower bounds are realized by **one nested chain of induced Clebsch subgraphs**. The final support at 16 is forced to be Clebsch; the two-step chart around any vertex has a Petersen second shell. For applications to #151, exceeding the table forces a triangle or the forbidden six-cell wedge chart. The table is sharp for these *support constraints*, not a claim that each lower witness embeds into a marked extremal host with all its degree budgets.

## The same object supplies all lower witnesses

Use the Clebsch graph whose vertices are the even subsets of a fixed five-set, with adjacency when their symmetric difference has size four. The five size-four differences give the five neighbors. Distinct size-four differences add (symmetric difference) to a size-two difference, with exactly two ordered presentations, so adjacent vertices have zero common neighbors and nonadjacent vertices have exactly two. This is the strongly regular example in [Devillers et al., Triangle-free graphs with diameter 2](https://arxiv.org/abs/2406.00246).

Encode a subset by the integer with its five indicator bits. Delete, in order,
```
0, 15, 17, 30, 3, 12
```
to get edge counts 40,35,31,27,24,20,17. This is a single nested witness, independent of any upper-bound enumeration.

## A near-saturation commutator: two missing paths cannot occur

For an n-site graph of the required type, write A for adjacency, D for the diagonal degrees, J for the all-ones matrix, and
```
B = 2(J−I−A) + D − A² .
```
Off the diagonal, B is zero on edges and equals 2 minus codegree on nonedges, with values in {0,1,2}; its diagonal is zero. The total unordered slack is `b = n(n−1)−2m−Σ_i binom(d_i,2)`. The commutator identity is
```
[A,B]_(ij) = (2−A_ij)(d_i−d_j).
```
A zero row of B therefore belongs to a maximum-degree vertex: the left side for that row is Σ_(u∈N(i))B_(uj)>=0. All zero rows have the same degree Δ.

For n>=8 **b=1 or b=2 is impossible**. Here is the check on the whole defect graph.
- If B is a matching of one or two unit edges, any endpoint a of defect edge ab having smaller degree than Δ must be adjacent to every zero-row vertex i, all of which also neighbor b: the equality (2−A_ia)(Δ−d_a)=A_ib forces both adjacencies. There are at least n−4 such vertices, impossible since a,b have just one common neighbor. Thus all degrees equal; B then has constant row sum, incompatible with some rows zero and some positive.
- If B has one double edge ab, its endpoints have no common neighbor. Any positive deficiency at a makes a adjacent to no zero-row vertex: adjacency would force Δ−d_a=2 and a common neighbor with b. Hence a is isolated, and the equations at a give Δ=1 and force b adjacent to every zero-row vertex. The equations at b give d_b=Δ, a contradiction. If neither endpoint is deficient, again all degrees equal, impossible for mixed row sums.
- If B is a two-edge path a–b–c of unit defect edges, the leaf argument forces a,c to have degree Δ. If b is deficient, any zero-row vertex not adjacent to b must neighbor both a,c. Also at most two zero-row vertices can neighbor b: each such vertex must see a or c, and a,b and b,c have just one common neighbor each. With n−3>=5 zero rows, at least three then see both a,c, impossible. If b is not deficient, regularity again contradicts the defect row sums.

At n=12,m=25 and n=14,m=32, degree balancing bounds b by two, so b would have to be zero. Saturation forces regularity by the commutator, incompatible with the total degree at those parameters. At n=15,m=36 even the balanced sequence has zero slack, likewise impossible. This is the near-saturated counterpart of the eight-site calculation.

## The remaining finite upper bounds, and the root-shell rigidity at 16

For 10, 11 and 13, the replay below rejects targets 18, 21 and 28 edges. Choose a maximum-degree root with d neighbors A and b remaining vertices B. A is independent; each B vertex sees at most two A sites, and its two-element attachment (if any) cannot repeat. Sort the attachment masks, possible by relabeling B, then exhaustively add the graph on B. A candidate addition is vetoed if it makes a triangle, a codegree-three pair, or a degree above the chosen maximum; all are monotone constraints. A degree-budget upper bound and the current number of available pairs safely prune branches. Deleting edges from a denser graph gives the tested target, so upward exclusion needs only one target at each n.

At n=16 the codegree inequality itself gives m<=40. At equality degree balancing is tight, so the graph is 5-regular and all nonedges have codegree two. At a root its five neighbors are independent, and every pair of those neighbors has a unique second common neighbor. These ten pairs label the ten remaining vertices. Adjacent second-shell labels cannot meet, since a shared first-shell vertex would make a triangle. Each label already has two first-shell contacts and needs three second-shell contacts; exactly three labels are disjoint from it. Hence all of those adjacencies are forced: the second shell is KG(5,2), the Petersen graph. This rooted description fixes the full graph up to isomorphism and makes the 1+5+10 layers intrinsic.

## Replay

```js
function pop(x){let z=0;for(;x;x&=x-1)z++;return z}
function exact(n,target){
 let nodes=0,charts=0;
 for(let D=2;D<n;D++){
  const b=n-D-1;if(Math.floor(n*D/2)<target||D+2*b+Math.floor(b*b/4)<target)continue;
  const a=new Int32Array(n),d=new Int8Array(n);
  function add(i,j){a[i]|=1<<j;a[j]|=1<<i;d[i]++;d[j]++;}
  function del(i,j){a[i]^=1<<j;a[j]^=1<<i;d[i]--;d[j]--;}
  for(let i=1;i<=D;i++)add(0,i);
  const masks=Array.from({length:1<<D},(_,i)=>i).filter(i=>pop(i)<=2);
  const used=new Set(), pairs=[];for(let i=D+1;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
  function ok(i,j){
   if(d[i]>=D||d[j]>=D||(a[i]&a[j]))return false;
   for(let s=a[i];s;s&=s-1)if(pop(a[31-Math.clz32(s&-s)]&a[j])>=2)return false;
   for(let s=a[j];s;s&=s-1)if(pop(a[31-Math.clz32(s&-s)]&a[i])>=2)return false;
   return true;
  }
  function finish(P,m){
   nodes++;
   if(m>=target)return Array.from(a);
   if(m+P.length<target)return null;
   const Dmax=Array(n).fill(0);
   for(const [i,j] of P){Dmax[i]++;Dmax[j]++;}
   let sum=0;for(let i=D+1;i<n;i++)sum+=Math.min(Dmax[i],D-d[i]);
   if(m+Math.floor(sum/2)<target)return null;
   while(P.length&&m+P.length>=target){
    const [i,j]=P.pop();add(i,j);
    const w=finish(P.filter(([u,v])=>ok(u,v)),m+1);
    if(w)return w;del(i,j);
   }
   return null;
  }
  function ini(i,start,m){
   if(m+2*(n-i)+Math.floor(b*b/4)<target)return null;
   if(i===n){charts++;return finish(pairs.filter(([u,v])=>ok(u,v)),m);}
   for(let j=start;j<masks.length;j++){
    const M=masks[j];if(used.has(M))continue;
    const L=[];let valid=true;
    for(let w=M;w;w&=w-1){const k=32-Math.clz32(w&-w);if(d[k]>=D){valid=false;break;}L.push(k)}
    if(!valid)continue;
    for(const k of L)add(k,i);
    if(L.length===2)used.add(M);
    const z=ini(i+1,j,m+L.length);if(z)return z;
    if(L.length===2)used.delete(M);
    for(const k of L)del(k,i);
   }
   return null;
  }
  const w=ini(D+1,0,D);if(w)return {n,target,yes:true,nodes,charts,w};
 }
 return {n,target,yes:false,nodes,charts};
}

for(const [n,m] of [[10,18],[11,21],[13,28]])if(exact(n,m).yes)throw Error("upper");
const V=Array.from({length:32},(_,x)=>x).filter(x=>pop(x)%2===0);
const order=[0,15,17,30,3,12,18,29,5,10,20,27,6,9,23,24],out=[];
for(let k=0;k<=16;k++){
 const P=V.filter(x=>!order.slice(0,k).includes(x));let m=0;
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)m+= +(pop(P[i]^P[j])===4);
 out.push(m);
}
if(out.join()!=="40,35,31,27,24,20,17,14,12,9,7,5,4,2,1,0,0")throw Error(out);
```

## Addendum: the same nested chain is extremal at every width through sixteen

Continue the deletion list with 18,29,5,10,20,27,6,9,23,24. The full edge-count list, from width 16 down to the empty graph, is
```
40,35,31,27,24,20,17,14,12,9,7,5,4,2,1,0,0.
```
The widths seven through nine are the exact [small support ceilings](https://github.com/eliottcassidy2000/math/blob/1811294843988b8036a2449735eca98154b6c1f0/research/erdos151_exact_simple_support_density_7_8_9_20261214.md). For six sites, a putative eight edges force maximum degree at least three. Maximum degree at least four gives fewer than eight by the root-neighbor bound, and at degree three the two second-shell sites must each see two of the three first-shell sites and also be adjacent to each other. Their two-subsets overlap, giving a triangle. At width five, Mantel equality for six edges is K₂,₃; alternatively a degree-three pivot leaves room for at most five and higher degree is weaker. Width at most four follows directly from Mantel. Thus this single chain attains the extremal maximum **at every width 0–16**, not only at those widths computed by the search. It is a nested sequence for the triangle/codegree support obstruction, not a nested construction of counterexamples to #151.
