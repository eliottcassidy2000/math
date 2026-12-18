# Six deletions in simplex products: K₂,₈ needs eight repairs, K₂,₉ needs nine

At the three-isolate threshold (six deletions), the fixed K₂,₈ product needs exactly **eight** new affine columns, and K₂,₉ needs exactly **nine**. Eight repairs are impossible for every n≥9. In both examples there is a signed bank in which a determinant-one basis survives every allowed deletion.

This extends the [K₂,₇ eight-repair result](https://github.com/eliottcassidy2000/math/blob/5a5036a74f9eb294f9b393b7641bb8cbd53a540d/research/heraclitus-simplex-product-third-isolated-vertex-exact-k27.md); these are optimal repairs to the fixed product, not bounds for freely redesigning the whole lattice bank.

## Necessary masks and the exhaustive lower bound

With n>6, six edge deletions cannot separate the left vertices. The only extra components are isolated right vertices. Isolating k of them costs 2k edges, leaving at most 6−2k deletions among the repairs. Modulo 2, the right masks therefore need weight at least 5, pairwise distance at least 3, and linear independence on every triple. Every repair column has odd support because the integral barycentric coordinates sum to one.

At seven repairs the zero sets have size at most two; pairs must be disjoint, at most one singleton can coexist, and an empty zero set cannot coexist with another. This gives at most four right vertices, so eight repairs are necessary for K₂,₈.

At eight repairs the zero sets have size at most three. The replay first chooses the small zero sets, then extends by triples. At most one singleton is possible. The empty set cannot coexist with a singleton or a double, but can coexist with triples; that case is included separately. A candidate family can be extended only by zero sets of distance at least three from all earlier ones. For n zero sets Z_i, column parity requires XOR_i Z_i to be 0 if n is odd and the all-ones mask if n is even. Binary triple independence excludes exactly those families in which two different nonzero right masks sum to a third. Every possible family of size at least nine is checked, not just families of exactly nine (deleting a right vertex changes column parity). None passes.

## Signed upper bounds

The replay contains the explicit right-barycentric matrices. All repair columns have left barycentric coordinate equal to the same fixed left vertex. At n=8 the eight zero masks are (7,25,42,76,112,146,164,193), a packing of eight triples; at n=9 they are the nine cyclic translates of {0,1,2,4} in Z/9. In both cases each column has five live positions; taking two negative signs in each column gives sum one. The displayed signings give a unit minor for every triple of right rows. For one and two isolates the weight and distance tests plus entries in {−1,0,1} give unit pivots after the remaining repair erasures, as in the linked cut argument. At three isolates no further repair can be erased, so the certified unit triple suffices.

## Exact replay

```js
function pop(m){let r=0;while(m){m&=m-1;r++}return r;}
const out=[], all=Array.from({length:256},(_,i)=>i), single=all.filter(x=>pop(x)===1), dbl=all.filter(x=>pop(x)===2), trip=all.filter(x=>pop(x)===3);
let best=0, checked=0;
function sets(T,F,C){if(T.length+F.length+C.length<Math.max(best,9))return;
 const n=T.length+F.length;
 if(n>=Math.max(best,9)){
  const Z=T.concat(F), x=Z.reduce((a,b)=>a^b,0);
  if(x===(n%2?0:255)){
   const S=new Set(Z.map(v=>255^v));
   if(Z.every((z,i)=>Z.slice(i+1).every(w=>!S.has(z^w)))){
    if(n>best){out.length=0;best=n}out.push(Z);
   }
  }
 }
 for(let j=0;j<C.length;j++){if(n+C.length-j<Math.max(best,9))break;
    const v=C[j];sets(T.concat(v),F,C.slice(j+1).filter(w=>pop(w^v)>=3));
 }
}
function pick(F,D){checked++;sets([],F,trip.filter(x=>F.every(y=>pop(x^y)>=3)));
  for(let j=0;j<D.length;j++){const v=D[j];pick(F.concat(v),D.slice(j+1).filter(w=>pop(w^v)>=3))}
}
pick([],dbl);for(const s of single)pick([s],dbl.filter(x=>pop(x^s)>=3));sets([],[0],trip);
if(best!==0||checked!==2620)throw Error('an eight-column bank for nine or more vertices');
const banks=[[[0,0,0,-1,-1,1,-1,-1],[0,-1,-1,0,0,-1,1,-1],[-1,0,1,0,-1,0,1,1],[1,1,0,0,1,1,0,1],[1,1,1,1,0,0,0,1],[1,0,-1,1,0,1,-1,0],[-1,1,0,1,1,0,1,0],[0,-1,1,-1,1,-1,0,0]],[[0,0,0,-1,0,1,-1,-1,1],[-1,0,0,0,-1,0,1,-1,-1],[1,-1,0,0,0,-1,0,1,1],[1,1,-1,0,0,0,1,0,1],[1,1,1,1,0,0,0,1,0],[0,1,1,1,-1,0,0,0,-1],[-1,0,-1,1,1,1,0,0,0],[0,-1,0,-1,1,1,-1,0,0],[0,0,1,0,1,-1,1,1,0]]];
function det(a,b,c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
for(const X of banks){
 const n=X.length, A=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)A.push([i,j,k]);
 if(X[0].some((_,j)=>X.reduce((s,x)=>s+x[j],0)!==1))throw Error("column sum");
 const masks=X.map(row=>row.reduce((t,x,i)=>t+(x!==0?1<<i:0),0));
 for(let i=0;i<n;i++){
  if(pop(masks[i])<5)throw Error("weight");
  for(let j=i+1;j<n;j++)if(pop(masks[i]^masks[j])<3)throw Error("distance");
 }
 for(const rows of A)if(!A.some(cols=>Math.abs(det(...rows.map(i=>cols.map(j=>X[i][j]))))===1))throw Error("unit triple");
}
```

This concerns finite local affine recovery, not Frobenius gluing across primes.
