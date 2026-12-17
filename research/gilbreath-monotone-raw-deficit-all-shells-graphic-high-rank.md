# All monotone raw-deficit shells retain an ordinary high-rank graph

The [raw-deficit pruning result](https://github.com/eliottcassidy2000/math/blob/5db185b5475acf303e13d673e0d98ad94822db51/research/gilbreath-prime2-deficit-shells-no-wrap-borrow-six-rank.md) embeds two adjacent physical shells in a graph, even though [uncoupled three-band data admit a Fano minor](https://github.com/eliottcassidy2000/math/blob/e2fb9fb3eb0810da715cd677c682559b5f413a70/research/gilbreath-prime2-three-band-fano-minor-and-bounded-width-rank.md). The physical statement actually works across **arbitrarily many** shells. The two monotone labels, not the width, are decisive.

For an ordinary corner take E,c with 0≤Δc≤ΔE, write s=floor(c/Q) and W=floor((E−c)/Q), and discard the high borrow if its full-Q low carrier is zero. The live high factors and their within-corner XORs form a subset of the nonzero vectors in
```
T_(s,W) = x^W y^s span{1,y},   y=1+x.
```
All their named subset ranks are simultaneously ordinary graph ranks **before physical crop**. Both s and W are nondecreasing; no bound on their spread is required. This is a high-register statement, not an identification of the three-view marked tensor with a graph.

## Glue triangles along an edge

Remove repeats of the pair (s,W) for construction purposes; identical named rows can be kept as parallel edges. Normalize one common power of x if needed. The two-dimensional space T_(s,W) is spanned by monic polynomials of consecutive degrees d=s+W and d+1, in the variable y. Its three nonzero vectors represent the three edges of a triangle.

On moving to a new pair, d strictly increases. If d increases by at least two, every nonzero new vector has higher degree than every earlier vector, so attach the triangle at just one graph vertex. If d increases by one, monotonicity says exactly one of the following happened:
* s increased by one: the first polynomial of the new triangle is the second of the last triangle;
* W increased by one: the first polynomial of the new triangle is the sum of the two last generators, since x=1+y.

In either case that common nonzero vector is the entire intersection with the **whole earlier span**: any other new vector has degree d+1, greater than the maximum earlier degree d. Attach the new triangle along the existing edge for the common vector, adding one new graph vertex. The two other edge-incidence vectors then add exactly one dimension and sum to the common edge, reproducing the polynomial relation. Induction yields a linear isomorphism between the accumulated span and the span of the edge-incidence vectors, not merely equality of full ranks. Restrict the final graph to the live high factors, discarding imaginary triangle edges if they were not supplied by a physical corner. They were used only to construct the representation.

The construction uses constant work per distinct pair once s,W are recorded. This supplies the ordinary high-rank oracle in the joint high/low cover across the entire monotone route. It does not claim that a subsequent crop, arbitrary phase vectors, or the full tensor preserves this graphic matroid; joint low masks and boundary corrections still matter. Nor does the graph show that the marked corners occur on a true-prime route.

## Exact replay

```js
function trial(steps){
 let s=0,W=0,edges=new Map(),next=1,names=[];
 const add=(r,u,v)=>edges.set(r,[u,v]);
 let p=1n;
 for(const [a,b] of steps){
   s+=a;W+=b;
   for(let j=0;j<b;j++)p^=p<<1n;
   const A=p<<BigInt(s),B=A<<1n,C=A^B;
   const rows=[A,B,C], found=rows.filter(x=>edges.has(x));
   if(found.length===0){
     const u=next++,v=next++;
     add(A,0,u);add(B,u,v);add(C,0,v);
   }else if(found.length===1){
     const [u,v]=edges.get(found[0]),t=next++;
     const [x,y]=rows.filter(z=>z!==found[0]);
     add(x,u,t);add(y,v,t);
   }else if(found.length!==3)throw Error("partial triangle");
   names.push(...rows);
 }
 const rk=V=>{
   const B=new Map();
   for(let z of V)while(z){
     const i=z.toString(2).length-1;
     if(B.has(i))z^=B.get(i);else{B.set(i,z);break;}
   }
   return B.size;
 };
 for(let j=0;j<24;j++){
   const R=names.filter(()=>rnd(2));
   if(rk(R)!==rk(R.map(x=>{const [u,v]=edges.get(x);
       return (1n<<BigInt(u))^(1n<<BigInt(v));})))throw Error("rank");
 }
}
let seed=983807;
function rnd(n){
 seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;
}
for(let j=0;j<1000;j++)trial(Array.from({length:12},()=>[rnd(4),rnd(4)]));
```
This compares 24,000 named subsets between polynomial elimination and the triangle graph. Monotonicity of both exact quotient labels is the hypothesis that excludes the abstract Fano fixtures.
