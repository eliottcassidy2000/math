# Counting frozen-apex extensions on cacti by finite Boolean transfer

[Weil's universal cactus guarantee](https://github.com/eliottcassidy2000/math/blob/6cf2bf67c73d22526bdd4c98134dcd964a598dd7/research/erdos151-frozen-apex-cactus-links.md) asks whether every frozen coloring of the old link admits spoke colors. Here the question is how many frozen colorings admit each possible set of allowed values at a marked root, including links with any number of odd cycles.

**Theorem.** The four counts (neither root bit, only 0, only 1, both) can be computed with a linear number of integer operations for any rooted connected cactus. The integers can grow exponentially with the number of edges, so this is an arithmetic-operation bound, not linear bit complexity. Count only distinct old colorings, not choices of extending spoke bits. For a disconnected link, multiply its component feasibility counts. An isolated apex neighbor with no link edge has its spoke forced red by the original certificate convention.

## Four states at vertices, sixteen around a cycle

The two frozen edge signs have Boolean relations T_0 and T_1, with everything allowed except pair (0,0) or (1,1), respectively. A rooted processed subgraph sends a mask M ⊆ {0,1} of feasible spoke bits at the root. Since different child blocks share only that root, the exact mask for the union is their intersection. Combine independent distributions by summing the product of their counts into the intersection.

A bridge with sign t sends the inverse image of the child mask under T_t. For a cycle through the root, enumerate its other vertices in order. Let D_i be the diagonal relation on the child mask at vertex i. Traverse the cycle, multiplying over the Boolean semiring:

    R = T_(first) D_1 T_(second) D_2 ··· D_(last child) T_(last edge).

The root mask is the diagonal of R: the choices at the start and finish must agree. Carry a histogram of the sixteen possible R values, first adding the two choices for the first edge, then convolving with the four child masks and the two choices for each next edge. Distinct frozen colorings may end in the same mask, but each is counted once: the Boolean product merges spoke assignments internally without multiplying them. The block-cut tree processes every bridge and cycle edge once.

For a bouquet of odd cycles of lengths l_i the failure fraction is also
`1 - 2∏(1-2^(-l_i)) + ∏(1-2^(1-l_i))`: each cycle uniquely forces a given root bit for one sign word by Weil's propagation argument, and the independent cycles fail only if both singleton masks occur. Two pentagons give root-mask counts (2,61,61,900), so 1,022 of 1,024 old patterns work. The two pentagons joined by a bridge give (2,93,93,1860). General cacti need not be bouquets; the cycle transfer retains the articulation data.

## Archive match and replay

[November's tournament spine grammar](https://github.com/eliottcassidy2000/math/blob/b8cd9b1a298f2e6cb98abc9153d633f74207af41/05-knowledge/results/spine_grammars_cutwidth_apexes_hankel_seams_20261104.md) also retains exactly 1,022 of 1,024 candidates, but there they are the odd Hamilton-path targets up to 2,047, with 7 and 21 missing. Its closing bound and this Boolean cycle relation are different reasons for losing two. The useful common test is to keep a small boundary state rather than count raw accepted objects.

The code below verifies all four masks by direct enumeration on six small rooted cactus shapes. Triangular blocks are used as abstract relation stress tests; this does not assert each frozen sign pattern on such links is a legal old host palette. The proof covers the test for each input coloring independently, and the pentagon case has Weil's physical interpretation.

```js
const T=[14,7]; // row-major Boolean matrices; bit 0 is entry 00
function mul(A,B){
 let z=0;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)
  for(let k=0;k<2;k++)if((A>>(2*i+k)&1)&&(B>>(2*k+j)&1))z|=1<<(2*i+j);
 return z;
}
function diag(m){return (m&1)|((m&2)<<2);}
function merge(A,B){
 const C=Array(4).fill(0n);
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)C[a&b]+=A[a]*B[b];
 return C;
}
function vertex(blocks){
 let A=[0n,0n,0n,1n];
 for(const b of blocks)A=merge(A,block(b));
 return A;
}
// A bridge has one child vertex. A cycle lists all child vertices
// in cyclic order, omitting its parent articulation.
function block({children,cycle=false}){
 const out=Array(4).fill(0n);
 if(!cycle){
  const X=vertex(children[0]);
  for(const t of T)for(let m=0;m<4;m++){
   let k=0;
   for(let i=0;i<2;i++)if(((t>>(2*i))&3)&m)k|=1<<i;
   out[k]+=X[m];
  }
  return out;
 }
 let H=Array(16).fill(0n); for(const t of T)H[t]++;
 for(const c of children){
  const X=vertex(c), J=Array(16).fill(0n);
  for(let a=0;a<16;a++)for(let m=0;m<4;m++)for(const t of T)
   J[mul(mul(a,diag(m)),t)]+=H[a]*X[m];
  H=J;
 }
 for(let a=0;a<16;a++)out[(a&1)|((a>>2)&2)]+=H[a];
 return out;
}
const ring=(n,c=[])=>({cycle:true,children:[c,...Array.from({length:n-2},()=>[])]});
const bridge=c=>({children:[c]});
const cases=[
 [ring(5),ring(5)],
 [ring(5),bridge([ring(5)])],
 [ring(3),ring(3),ring(3)],
 [ring(3,[ring(3)]),ring(4,[bridge([ring(3)])])],
 [ring(4,[ring(3),ring(3)])],
 [ring(3),bridge([ring(3),bridge([ring(3)])])],
];
function direct(tree){
 let n=1,E=[];
 function emit(v,blocks){
  for(const {cycle,children} of blocks){
   let p=v;
   for(const c of children){let w=n++;E.push([p,w]);emit(w,c);p=w;}
   if(cycle)E.push([p,v]);
  }
 }emit(0,tree);
 const out=Array(4).fill(0n);
 for(let z=0;z<1<<E.length;z++){
  let m=0;
  for(let x=0;x<1<<n&&m!==3;x++){
   const r=x&1;if(m>>r&1)continue;
   if(E.every(([a,b],i)=>(x>>a&1)!==(z>>i&1)||(x>>b&1)!==(z>>i&1)))m|=1<<r;
  }
  out[m]++;
 }
 return [out,n,E.length];
}
const result=cases.map(tree=>{
 const [Y,n,e]=direct(tree), A=vertex(tree);
 if(A.some((x,i)=>x!==Y[i]))throw Error("cactus histogram");
 return [n,e,A.map(String)];
});
console.log(result);
```
