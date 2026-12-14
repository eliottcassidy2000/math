# One marked return hub recovers the entire open walk transfer

The [equal-length feedback construction](https://github.com/eliottcassidy2000/math/commit/02d37ecea7b6573024eae8632ebcda6bd08c764f) reads signed determinants of the open transfer. A different geometry keeps **every entry**, including in cases where all disjoint-routing contributions cancel. Route every return through one common marked vertex and assign independent source/sink addresses by the lengths of two shared chains. This is a polynomial-size binary graph; no weighted spectral oracle is needed.

## A closed board for every ordered terminal entry

Let M be an n-vertex binary directed adjacency matrix (n≥2), with distinct marked sources a_0,…,a_(a−1) and sinks b_0,…,b_(b−1), all terminals disjoint. Put D=n−1 and
```
C=I−zM;     f=det C;     P_ij=adj(C)[a_i,b_j].
```
Each P_ij is a polynomial in z of degree at most D, with constant term zero because the ports are distinct. The construction adds exactly D a b vertices and satisfies
```
det(I−z M*) = f(z) − sum_(i,j) z^[n + D(b i+j)] P_ij(z).
```
The degrees through n recover f. For each pair, the next D degrees indexed by b i+j recover all coefficients of P_ij, with one common known minus sign. Divide by f, which has constant term 1, to read every formal walk series C^(-1)[a_i,b_j].

Construct the return gadget as follows. Use a hub h, an incoming chain with vertices at distances 1,…,n−2+D(b−1) from h, and an outgoing chain with vertices at distances 1,…,D b(a−1) from h. At distance zero each chain means h. Attach b_j by an edge to the incoming chain at distance n−2+D j. Attach a_i by an edge from the outgoing chain at distance D b i. Every new b_j-to-a_i return then has exactly the length n+D(b i+j), and the part on new vertices has no directed cycle. The new-vertex count is 1+(n−2)+D(b−1)+D b(a−1)=D a b.

Eliminate new vertices by the Schur complement. Their triangular block has determinant one, and the remaining matrix is C−u v^T, with u_(b_j)=z^[n−1+D j], v_(a_i)=z^[1+D b i] and zero elsewhere. The determinant identity det(C−u v^T)=f−v^T adj(C)u gives the formula over the integers. The rank-one update is the algebraic version of the shared hub: a vertex-disjoint cycle family cannot use two separate returns. This argument works for a cyclic base graph as well as a DAG. In a cyclic graph the raw degree bands are cofactors, not walk counts until divided by f.

## Layered boards and the absence of sign cancellation

For a DAG, f=1. If all nonzero source-to-sink paths have lengths in a known interval of D successive **positive** integers, use the same spacing D and omit the n−2 trunk. This takes 1+D(ab−1) new vertices. If every path between the marked layers has the same length, set D=1: the entire a×b path-count matrix is read from a single coefficient block, using just ab new vertices. Ordered products of rectangular matrices fit this case by taking a separate bank at each layer.

For the complete directed 2×2 bipartite board the equal-weight open path determinant is zero. But the four open entries are all z, and the shared-hub read gives det(I−z M*)=1−z³−z⁴−z⁵−z⁶. Each route appears in a separate coefficient. The signed determinant is then available by postprocessing the recovered matrix, not by treating a cancelled coefficient as nonexistence.

The disjoint degree packing cannot be shortened **within a one-slot-per-coefficient scheme** for arbitrary independent open coefficients on a complete interval: two overlapping slots can be fooled by boards having a single private forward path at one of the two encoded lengths. Such boards have the same f=1. This is not a lower bound for nonlinear encodings, multiple reads, arbitrary precision, or restriction to one given graph.

## Tournament interpretation and limits

Apply the [tied-seam two-parity construction](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) to M* on N=n+Dab vertices. Its two Pfaffian parity reads, on a marked tower of at most 2N+4 tournament vertices, recover the single polynomial above. This still involves the prescribed averages, not one physical Pfaffian sample. The ordinary unaugmented spectrum does not recover the transfer, and forgetting the terminal order forgets which bins represent which pairs.

The polynomial identity and coefficient decoder commute with reduction at every prime on the binary graph. For the tournament implementation, at 2 use the signed integral coefficient extraction and known division before reducing, as in Littlewood's proof. This is finite marked linear correspondence data. It does not assert that the ordinary characteristic polynomial of a semilinear Frobenius matrix descends under changes of frame, or construct an absolute shtuka.

## Exact replay

The following checks the full formula at 60 integer evaluations, with several cyclic bases and rectangular port banks.

```js

function det(A){
 A=A.map(r=>r.slice());const n=A.length;let p=1n,sign=1n;
 for(let k=0;k<n-1;k++){let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0n;
   if(i!==k){[A[i],A[k]]=[A[k],A[i]];sign=-sign;}
   const x=A[k][k];
   for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let y=x*A[i][j]-A[i][k]*A[k][j];if(y%p)throw Error("inexact");A[i][j]=y/p;}
   for(let i=k+1;i<n;i++)A[i][k]=0n;
   p=x;
 }
 return n?sign*A[n-1][n-1]:1n;
}
const idminus=(M,z)=>M.map((r,i)=>r.map((x,j)=>BigInt(i===j)-z*BigInt(x)));
function hub(M,A,B,D=M.length-1,trunk=M.length-2){
 const n=M.length,a=A.length,b=B.length;
 const inmax=trunk+(b-1)*D,outmax=(a-1)*b*D,N=n+1+inmax+outmax;
 const G=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)G[i][j]=M[i][j];
 const X=k=>n+k,Y=k=>k?n+inmax+k:n;
 for(let k=1;k<=inmax;k++)G[X(k)][X(k-1)]=1;
 for(let k=1;k<=outmax;k++)G[Y(k-1)][Y(k)]=1;
 B.forEach((u,j)=>G[u][X(trunk+j*D)]=1);
 A.forEach((u,i)=>G[Y(i*b*D)][u]=1);
 return G;
}
let state=74123,cases=0;
const rand=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state>>>30;};
for(const [n,a,b] of [[2,1,1],[4,1,3],[4,2,2],[5,2,3],[6,3,3]]){
 const A=Array.from({length:a},(_,i)=>i),B=Array.from({length:b},(_,i)=>n-b+i),D=n-1;
 for(let rep=0;rep<3;rep++){
   const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&rand()>1)));
   const G=hub(M,A,B);
   if(G.length!==n+D*a*b)throw Error("size");
   for(const z of [1n,2n,-1n,3n]){
     const C=idminus(M,z);
     let want=det(C);
     for(let i=0;i<a;i++)for(let j=0;j<b;j++){
       const u=A[i],v=B[j],adj=det(C.filter((_,x)=>x!==v).map(r=>r.filter((_,y)=>y!==u)));
       want-=( (u+v)%2?-adj:adj ) * z**BigInt(n+D*(b*i+j));
     }
     if(want!==det(idminus(G,z)))throw Error([n,a,b,rep,String(z)]);
     cases++;
   }
 }
}
console.log({cases});

```

## What survives a finite Frobenius change of frame

For a finite field automorphism σ of order h and a σ-semilinear map x↦Mσ(x), the ordinary polynomial of M is not a frame invariant. Use the linear clock lift on h marked layers instead: the block from phase i to i+1 is σ^i(M), cyclically, with rows as outgoing ports. If M is replaced by S⁻¹Mσ(S), the lift changes by conjugation with the block diagonal matrix diag(S,σ(S),…,σ^(h−1)(S)). Its characteristic generating polynomial is
```
det(I−z L) = det(I−z^h M σ(M) ··· σ^(h−1)(M)).
```
Eliminate the other h−1 layers, whose internal block is triangular, to see the identity. Open clock transfer records the individual consecutive products with their start and end phase; these transform by the two endpoint frames, not a single similarity. The shared-hub adjugate identity can be applied algebraically to this linear lift when the endpoint marks are specified and transported. The binary tournament implementation above is only claimed for binary base boards; this finite-field statement does not manufacture a signed encoding for arbitrary field coefficients.

The distinction already matters in one dimension over F₄ with σ(x)=x². The frame change S=ω for a primitive ω changes coefficient 1 to ω. Both semilinear maps have the same two-step norm, 1, and the same unmarked closed clock polynomial 1−z². Their written one-step coordinate coefficient differs. The finite norm closes a named finite Frobenius cycle, not a comparison across all primes or an absolute shtuka.
