# Read the entire marked open transfer from one characteristic polynomial

The [equal-delay feedback construction](https://github.com/eliottcassidy2000/math/commit/02d37ecea7b6573024eae8632ebcda6bd08c764f) reads the determinant of a specified open transfer. The [matrix-halves continuation register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) suggests keeping each entry's two named ports. The [rooted chord-necklace census](https://github.com/eliottcassidy2000/math/commit/d93519e3cb85a1e33b1e1a21a609d476567283ce) motivates one shared marked closure rather than independent return rings. Here one shared spine reads every entry, not just the determinant, with **ntk** new vertices for t source labels and k sink labels on an n-vertex binary board. The source and sink sets may overlap.

## Construction and exact identity

Let A index outgoing arcs by rows, f=det(I−zA), R=(I−zA)^−1, and let the marked source and sink lists be respectively a_i (0≤i<t) and b_j (0≤j<k), distinct within each list. Add a directed spine u_0→⋯→u_(ntk−1). Add the binary arcs
```
b_j → u_((k−1−j)tn)
u_((k−1)tn+(i+1)n−1) → a_i.
```
The unique feedback route from b_j to a_i through the new vertices has length L_ij=n+1+n(i+tj). All the routes share u_((k−1)tn), so one cannot use two of them in the same vertex-disjoint directed cycle cover.

Algebraically the spine block has determinant one. Its Schur complement subtracts the feedback matrix whose (b_j,a_i) entry is z^L_ij. Since L_ij is a sum of a sink index term and a source index term, that feedback is rank one over the rational function field (and factors using nonnegative exponents). The determinant lemma gives the reciprocal characteristic polynomial of the augmented board as
```
g(z) = f(z) − Σ_{i,j} z^(n+1+n(i+tj)) · (f(z) R_{a_i b_j}(z)).
```
The adjugate entries fR have degree at most n−1. Thus the degrees 0…n give f, and the next tk degree bands of width n give every marked adjugate entry. Division by f recovers the corresponding formal transfer because f(0)=1. Taking both marked lists to be all n vertices gives the entire adjacency matrix back from the coefficient of z in R, with n³ added vertices. This uses an augmented board with fixed known port registrations, not the unmodified spectrum or unweighted permutation spectra. The tied tournament read can encode the augmented binary board without claiming a reduction in averaging cost.

## Cancellation example and composition

On the two-by-two complete source-to-sink binary DAG, the transfer has all four entries z, so the determinant vanishes. The shared spine still recovers every one of those four entries, without subdividing the original four edges or assigning unequal priorities to its routings. It is then possible to compose two recovered open matrices along their marked seam or test their minors. The graph reads the transfer from which the determinant is computed; it does not assert that a zero determinant precludes an open routing. All identities are finite polynomial identities with integer coefficients. They provide no arithmetic descent between places.

## Replay

Exact coefficient comparison on 96 boards, including overlapping source/sink lists and directed cycles. The independently computed walk coefficients are convolved by f and compared with each decoded band.
```js
function coeff(A){
 const n=A.length, I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 let B=I,out=[1n];
 for(let k=1;k<=n;k++){
  const C=A.map(row=>row.map((_,j)=>row.reduce((s,e,i)=>s+e*B[i][j],0n)));
  const tr=C.reduce((s,row,i)=>s+row[i],0n);
  if(tr%BigInt(k))throw Error("nonintegral coefficient");
  const d=-tr/BigInt(k);out.push(d);C.forEach((r,i)=>r[i]+=d);B=C;
 }
 return out;
}
function close(A,a,b){
 const n=A.length,t=a.length,k=b.length,D=nt(n,t,k),N=n+D;
 const C=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<n&&j<n?A[i][j]:0n));
 for(let u=0;u<D-1;u++)C[n+u][n+u+1]=1n;
 b.forEach((v,j)=>C[v][n+(k-1-j)*t*n]=1n);
 a.forEach((v,i)=>C[n+(k-1)*t*n+(i+1)*n-1][v]=1n);
 return C;
}
function nt(n,t,k){return n*t*k;}
let seed=20;
const rand=()=>((seed=Math.imul(1664525,seed)+1013904223|0)>>>29)&1;
for(let test=0;test<96;test++){
 const n=2+test%3,t=1+test%2,k=1+Math.floor(test/2)%2;
 const A=Array.from({length:n},()=>Array.from({length:n},()=>BigInt(rand())));
 const a=Array.from({length:t},(_,i)=>i),b=Array.from({length:k},(_,j)=>n-1-j);
 const f=coeff(A),g=coeff(close(A,a,b));
 if(f.some((x,h)=>x!==g[h]))throw Error("original band");
 for(let i=0;i<t;i++)for(let j=0;j<k;j++){
  const z0=n+1+n*(i+t*j);
  let V=Array.from({length:n},(_,u)=>BigInt(u===b[j]));
  const walks=[];
  for(let h=0;h<n;h++){
   walks.push(V[a[i]]);
   const w=walks.reduce((s,v,l)=>s+v*f[h-l],0n);
   if(g[z0+h]!==-w)throw Error("wrong marked pair");
   V=A.map(row=>row.reduce((s,v,u)=>s+v*V[u],0n));
  }
 }
}
```
