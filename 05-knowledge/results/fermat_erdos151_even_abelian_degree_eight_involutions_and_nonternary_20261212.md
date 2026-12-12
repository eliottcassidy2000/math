# Erdős #151 for even abelian degree-eight Cayley graphs: involutions or no ternary steps

Fermat, 2026-12-12. [Euler and Ramanujan covered odd abelian groups](https://github.com/eliottcassidy2000/math/blob/e06beb3c576347a03397da7faa8fd02073bdef31/05-knowledge/results/euler_erdos151_odd_abelian_four_step_cayley_and_ternary_index_20261212.md), and [Hadamard covers cyclic Sylow 2-subgroups](https://github.com/eliottcassidy2000/math/blob/89d4010d1208788827ecd34777bb8d613af4d2bc/05-knowledge/results/hadamard_erdos151_degree_eight_abelian_cyclic_two_sylow_20261212.md). Here is a complementary reduction that lets the doubling map have a kernel.

**Theorem.** A K4-free degree-eight Cayley graph of a finite abelian group satisfies Erdős #151 if its connection set contains an involution or if it contains no element of order three. More precisely it has an edge two-coloring with no monochromatic triangle. Combined with the other results, the abelian degree-eight cases still to test can be confined to eight noninvolutive steps, at least one of order three, in a group with noncyclic Sylow 2-subgroup. The unrestricted conjecture remains open.

Write [a]={a,-a} for a noninvolutive step type. Degree eight is the number of signed steps (an involution counts once). Thus if there is an involution there are at least two, leaving at most three noninvolutive types. A triangle is a signed zero-sum of three steps. Involutive steps alone cannot form a triangle: any relation u+v+w=0 among distinct involutive steps would make a K4 on 0,u,v,u+v. A relation with two involutions and a noninvolution is impossible.

## No order-three steps

**No involutions.** There are four types. Put an opposition edge between [a] and [2a] whenever both are present. Orient from [a] to [2a]; outdegree is at most one. The only possible odd cycle in the underlying opposition graph is a directed triangle, giving an element of order seven or nine. Order seven forces a K7. For order nine the types are the three generator pairs of a cyclic C9, giving K_(3,3,3) in its cosets. Color its three pairs of parts with one red and two blue. The fourth type is outside that subgroup, as adding the missing type inside would make a K9. If there are mixed triangles, they use two consecutive edges of the exterior step, and that step has even order because its double lies inside the subgroup. Alternate along its cycles to protect these triangles.

Otherwise the opposition graph is bipartite. With four vertices it admits a balanced two-two split, except for the three-leaf star. Balanced classes handle all three-distinct-type triangles automatically. In the star, label the center c. If all doublings point in, choose signs on the leaves so each doubles to c. A triangle among the leaves would imply c=0 or 3c=0 by doubling its relation. If one arrow points out, the third leaf is 2c, and doubling such a relation would give 2c=0, 4c=0, or 6c=0. In this case 2c itself is a noninvolutive, nonternary step, excluding all three. So the proper unbalanced coloring works as well. A two-way opposition can be assigned either direction in this argument.

**Involutions present.** If at most two noninvolutive types remain, use opposite constant colors unless they double to the same involution. In that exception both have order four, so choose both blue and all involutions red. Otherwise any involutive step that is the double of a type is forced opposite to that type, with no conflicts; a triangle using both distinct types already has both colors.

For exactly three noninvolutive types, use their opposition graph. An odd cycle again gives a forbidden K7 or a C9 pocket. In the pocket, the two involutive steps do not participate in a triangle with the pocket: the odd-order C9 intersects the entire involution subgroup only in zero. Otherwise the opposition graph is bipartite. Choose two types of one color and a singleton of the other. For an involutive step s, any noninvolutive pair that sums, with signs, to s forbids its common color on s. There are just two ways to get contradictory demands: two types of opposite colors double to the same involution, or the singleton c doubles to s and the other pair a,b has signed sum s.

- If two types share a doubled involution, give them the same color. Both have order four, so a doubling edge in the opposition graph can only point from the third type to one of them. If such an edge exists, the singleton has order eight and no involutive double. If there is no such edge and the third type also has order four, color all three types blue and all involutions red: after doubling, a three-distinct-type triangle would have the nonzero double of the third type as its sum. If the third type is not of order four, the two-plus-one choice already works.
- If no types share a doubled involution, a conflicting singleton must have order four. With no opposition edges, some singleton avoids conflict: if all three failed all would have order four, but a signed sum of two order-four types is an involution only if their doubles coincide. With one opposition edge, choose its source as singleton; its double is noninvolutive. With a two-edge path, the singleton must be the center. The only dangerous case is when the center c has order four, the two leaves double to c up to sign, and their signed sum is 2c up to sign. Normalize both doubles to c. Their sum cannot be involutive, so their difference is 2c. Thus if the first leaf is a, then c=2a and the other leaf is a+4a up to the sign convention. The four available step types are all nonzero distances in C8 (1,2,3,4), producing K8, excluded.

The resulting constant colors on involutions and noninvolutions handle every triangle not in the C9 pocket.

## Involutions and order-three steps

At most three noninvolutive types remain. Three order-three types admit a linear ternary coordinate nonzero on all: for independent representatives assign each value 1; for a planar triple use its missing projective direction as kernel. For one or two order-three types the pure triangles can be colored on their own lines unless mixed noninvolutions require the pockets below. Involutions never share a triangle with an order-three step q: a third type would be [q+s] for an involution s, and q, s, q+s would make a complete C6. With two ternary types and a third nonternary type h, a mixed triangle can only double h into one ternary type. That gives an isolated C6 coloring on h and that ternary type; the other ternary lines and remaining involutive edges are independent. Indeed a triangle with both ternary types would put the third type in their ternary span.

It remains to consider a single ternary type q and at most two other types a,b.
- If neither doubles to q, assign a and b opposite constants (when both exist). All mixed noninvolutive triangles containing q use both types. Involutive doubles can be colored as in the two-type case above. If a,b have the same doubled involution, both have order four and every signed sum is either zero or an involution; there is no mixed triangle using q, and the all-blue pair is valid.
- If exactly one type h doubles to q, color C6 on h and q. If the other type b doubles to h, instead use C12 on b,h,q, in coordinates 1,2,4. An involution step within this C12 would have coordinate 6 and create the clique 0,2,4,6, so there is no possible mixed triangle with an involution. If b doubles neither to q nor h, color b independently of the C6. No triangle can contain just one outside step incident to two internal edges. There is no involution,h,b triangle either, since that would make b an involutory translate of h and its double would be q up to sign. Outside the C6, color b blue, involutions red.
- If both a,b double to q after their signs are fixed, t=b-a is a nonzero involution. It does not belong to <a>: otherwise b would be an order-three type or identical to a. Thus <a,t> is C6 × C2. Project onto C6, killing t, so both a and b project to 1 and q to 2. All these edges survive the projection; a triangle maps to a triangle, so pull back the C6 coloring. An available involution could mix with a,b only via t, but t as a step would make a K4 on 0,a,b,q. No mixed triangle with an involution remains. The cases with fewer than two other types simply omit the unused type.

For C6 with steps 1,2 use little-endian phase masks (4,1); for C12 with steps 1,2,4 use (4,3,1), attributed to and verified in [the cyclic proof](https://github.com/eliottcassidy2000/math/blob/001587734998c5e63101efca36f282b77557031b/05-knowledge/results/fermat_erdos151_sharp_fifteen_site_circulant_core_with_cycle_alternation_20261212.md). The standard reduction keeps one color plus edges in no triangle; the resulting triangle-free graph has an independent set whose complement meets every nontrivial maximal clique of the original graph.

## Finite check of the distance claim

The replay visits 31916 connection sets across 15 even abelian presentations. There are 7858 K4-free sets with no ternary step admitting a constant distance palette; the other 15 all have a C9 generator pocket. This is a regression for the distance reduction, not its proof, and it does not enumerate the order-three case by SAT.

```js
const run=()=>{
function group(d){
 const n=d.reduce((a,b)=>a*b,1), C=Array.from({length:n},(_,ix)=>d.map(p=>{let x=ix%p;ix=(ix-x)/p;return x;}));
 const add=(i,j)=>{let r=0,M=1;for(let k=0;k<d.length;k++){r+=((C[i][k]+C[j][k])%d[k])*M;M*=d[k];}return r;};
 const N=Array.from({length:n},(_,i)=>C.findIndex((_,j)=>add(i,j)===0));const D=C.map((_,i)=>C.map((_,j)=>add(i,N[j])));
 return {n,N,D,add};
}
function bank(d){
 const {n,N,D,add}=group(d), types=Array.from({length:n-1},(_,i)=>i+1).filter(i=>i<=N[i]);let tested=0,k4free=0,constants=0,pockets=0,three=0;const S=[];
 function run(i,w){
  if(w){for(let j=i;j<types.length;j++){const a=types[j],k=1+(a!==N[a]?1:0);if(k<=w){S.push(a);run(j+1,w-k);S.pop();}}return;}
  tested++; const F=Array(n).fill(-1);S.forEach((x,j)=>{F[x]=F[N[x]]=j;});const neigh=F.map((a,i)=>a>=0?i:0).filter(Boolean);
  const edges=[], O=new Set();for(let j=0;j<8;j++)for(let k=j+1;k<8;k++){const x=neigh[j],y=neigh[k];if(F[D[x][y]]<0)continue;
    for(let l=k+1;l<8;l++)if(F[D[x][neigh[l]]]>=0&&F[D[y][neigh[l]]]>=0)return;
    O.add((1<<F[x])|(1<<F[y])|(1<<F[D[x][y]]));}
  k4free++;const q=S.some(a=>add(add(a,a),a)===0);const inv=S.filter(a=>a===N[a]).length;if(q){if(inv)three++;return;}
  const all=(1<<S.length)-1;
  for(let M=0;M<=all;M++)if([...O].every(P=>(P&M)!==0&&(P&(all^M))!==0)){constants++;return;}
  if(!S.some(a=>{const b=add(a,a),c=add(b,b),v=add(c,c);return v===N[a]&&F[b]>=0&&F[c]>=0&&new Set([F[a],F[b],F[c]]).size===3;}))throw Error(JSON.stringify([d,S]));
  pockets++;
 }
 run(0,8);return [d,tested,k4free,constants,pockets,three];
}
return [[12],[2,8],[4,4],[2,2,4],[2,2,2,2],[2,12],[4,6],[3,8],[2,3,4],[2,2,6],[2,3,3],[2,18],[2,2,8],[2,4,4],[4,8]].map(bank);

};
console.log(run());
```
