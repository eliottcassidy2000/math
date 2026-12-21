# The determinant-two crown also has a sharp rectangle budget

For the [marked wheel crown](https://github.com/eliottcassidy2000/math/blob/480f89fe688e473de2263c860a0aa35734af0d1c/research/hadamard-gilbreath-crown-tensor-sharp-carrier.md), permute columns so the acceptance matrix is A=J₃−I₃. At k independent sites it is A^⊗k. A rectangle is an independent prefix set times an independent suffix set, required to contain only accepted pairs. Then **exactly 3^k rectangles are needed**, even allowing overlaps, and the same number suffices for a disjoint partition. Each optimal cover is necessarily disjoint and consists entirely of maximal rectangles.

To see this, at each coordinate the row and column projections of an accepted rectangle are disjoint subsets of a three-letter set. Their size product is at most 2, so a rectangle contains at most 2^k pairs. There are 6^k accepted pairs. This forces at least 3^k rectangles, attained by one rectangle per complete prefix. At equality each projection must have combined size 3, with sizes (1,2) or (2,1), and the row and column sets must be the full products of their projections. Therefore the enumeration problem is a literal exact tiling by the 6^k boxes obtained by choosing one nonempty proper row subset per coordinate and its complement for the column subset.

The numbers of optimal labelled covers at k=1,2,3 are **2, 28, 154,952**. The simple coordinatewise choice of which shore uses a singleton yields just 2^k covers; most optimal covers can vary that choice across boxes. At the wheel-through-17 example k=8, the exact integral multi-cut Smith rank drops mod 2 to 256, but the independent rectangle budget remains 6,561.

```js
function count(k){
 const V=Array.from({length:3**k},(_,v)=>Array.from({length:k},(_,i)=>Math.floor(v/3**i)%3));
 const E=V.flatMap((a,i)=>V.map((b,j)=>[i,j]).filter(([,j])=>a.every((x,h)=>x!==V[j][h])));
 const B=[];
 for(let a=0;a<6**k;a++){
  const C=Array.from({length:k},(_,i)=>1+Math.floor(a/6**i)%6);
  let U=0n;
  for(let e=0;e<E.length;e++){
   let [i,j]=E[e];if(C.every((m,h)=>(m>>V[i][h]&1)&&!(m>>V[j][h]&1)))U|=1n<<BigInt(e);
  }
  B.push(U);
 }
 const I=E.map((_,i)=>B.filter(b=>b>>BigInt(i)&1n)), M=new Map([[0n,1n]]);
 function rec(x){
  if(M.has(x))return M.get(x);let c=null;
  for(let i=0;i<E.length;i++)if(x>>BigInt(i)&1n){
   let a=I[i].filter(b=>(b&x)===b);if(c===null||a.length<c.length)c=a;if(c.length<=1)break;
  }
  let s=0n;for(let b of c)s+=rec(x^b);M.set(x,s);return s;
 }
 return rec((1n<<BigInt(E.length))-1n);
}
if([1,2,3].map(count).join()!=="2,28,154952")throw Error("crown cover");
```

This compares Boolean gluing cost with the rational and mod-2 rank of the same named flattening. It does not identify the two notions, and does not assert consecutive-prime realizability.
