# Read the marked triangle and four-slot tournament deck from positive Laplacian weights

December 12, 2026. The [three-doubling cubic test](https://github.com/eliottcassidy2000/math/commit/63e92640d7ece7fd2734d44988734e3ca05e3abd) detects whether a regular seam is a carousel. A different read localizes the obstruction: the absolute cubic and quartic moments of **one orientation**, using only weights 1 and 2, recover the cyclic triples and the complete four-vertex motif type on each specified four-set. In a diamond they also name the source or sink. No regularity is needed. This is a marked deck inside a tournament, not a result about the Hamilton metagraph operator or reconstruction of the entire labeled orientation.

## Locality by a multinomial modulus

For tournament adjacency \(A\) write \(d_i(w)=\sum_{i\to j}w_j\) and \(L(w)=\operatorname{diag}(d_i(w))-A\operatorname{diag}(w)\), the weighted outgoing Laplacian. Set \(p_k(w)=\operatorname{tr}(L(w)^k)\). This is homogeneous of degree \(k\). For a subset \(S\) and a monomial \(w^\alpha\) with support exactly \(S\), \(|\alpha|=k\), the coefficient in the ambient \(p_k\) equals the intrinsic coefficient of the tournament induced on \(S\), **modulo \(k!/\prod_{i\in S}\alpha_i!\)**.

Indeed set weights outside \(S\) to zero; this does not change that coefficient. The matrix is block triangular with the induced weighted Laplacian on one diagonal block and only diagonal linear forms \(d_i(w)\) for outside vertices on the other. Each outside contribution is a \(k\)-th power of an integer linear form and has the claimed multinomial factor. In particular for \(|S|=k\) use the squarefree coefficient and modulus \(k!\).

No zero weights are needed for the physical read. Increase each mark separately from 1 to 2, keep every unmarked weight at 1, and take the alternating sum
\[
 c(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|}p_{|S|}(\mathbf 1+\mathbf 1_U).
\]
All monomials that omit a mark vanish under these differences. The degree budget leaves only the squarefree monomial of \(S\), on which the difference is 1. The same 16 weightings of a marked four-set give its quartic and all four cubic reads. To obtain the whole marked deck, cache all weightings doubling at most four vertices.

## The two residue tables

On a triple, \(c(S)\equiv 3\pmod6\) exactly for a directed cycle, and is zero otherwise. The diagonal cube terms omit the index of the diagonal, and a directed triangle contributes three products of its three negative off-diagonal entries.

On a four-set the quartic residue and the number of cyclic triples are:
 
| Induced type | Cyclic triples | \(c(S)\bmod24\) |
|---|---:|---:|
| transitive | 0 | 0 |
| directed triangle with a source above it | 1 | 0 |
| directed triangle with a sink below it | 1 | 12 |
| strongly connected | 2 | 16 |

For the quartic, the diagonal fourth powers omit their own indices. The three-off-diagonal terms from a directed triangle give \(-4\sum_{v\in C}d_v\prod_{v\in C}w_v\). A directed 4-cycle gives \(+4\prod_{v\in S}w_v\). There is no closed walk using just one or two off-diagonals in a tournament. For a triangle with a source, no triangle vertex beats the fourth vertex; with a sink, all three do. In the strong type there is one 4-cycle and two triangles, with two and one outgoing arcs, respectively, toward their missing fourth vertex. For instance use \(i\to j\) for \(i<j\) on \(0,1,2,3\) except for \(3\to0\). The squarefree coefficient is then \(4-4(2+1)=-8\). The missing vertex of the unique cyclic triple is the named source or sink of a diamond. In particular the **difference** of the two orientation quartics modulo 24 tells exactly whether this precise four-set is a diamond, even when outside vertices contribute arbitrarily many common predecessors and successors.

### If the reader uses the full ordinary blowup

Replace a doubled child by a transitive pair, every other child by a singleton. The full unweighted Laplacian contains the quotient spectrum and one extra scalar \(d_i(w)+1\) at each doubled slot \(i\). For a marked \(k\)-set the alternating sum of these extras vanishes unless \(i\) beats every other mark: otherwise one of the other \((k-1)\) differences kills it. If it does beat every other mark, its contribution is \(\Delta^{k-1} t^k\) at an integer \(t\), congruent to \(k!(k-1)/2\bmod k!\) (expand the falling-factorial basis, or use the first two terms of a forward difference). Consequently the full unweighted blowup gives the same cubic residues, and the full quartic table becomes \(12,12,12,16\) in its displayed order. The marked cubic deck still splits transitive from the two diamond types, but these particular absolute residues now lose the distinction between the diamond source and sink. This isolates what the quotient read contributes beyond the raw blowup.

## Archive draws and replay

* [Finite-difference digit failure](https://github.com/eliottcassidy2000/math/commit/36d018f8c75d5712c18f115b282dd4c7746e9944): do the finite differences over the integers before reducing, keeping track of the factorial.
* [Fano three-shadow and Frobenius normal form](https://github.com/eliottcassidy2000/math/commit/39d9678e7cb0796f9bc3b8ab4fbb7c4f3b35c99e): read the lower-dimensional marked shadow alongside the four-slot type to recover the exceptional vertex.
* [Erased multinomial carry depths](https://github.com/eliottcassidy2000/math/commit/bdb5ef44fa86115c66cd2216b66eb35146be0fa6): use the exact multinomial divisor to erase ambient contributions, not a numerical subtraction of outside eigenvalues.

The replay exhausts all 1,024 labeled tournaments on five vertices, including every choice of the marked three-set or four-set. It uses only positive weights for the measurements.

```javascript
const mod=(a,m)=>(a%m+m)%m;
const N=5, pairs=[];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)pairs.push([i,j]);
const pc=a=>a.reduce((x,z)=>x+z,0), comb=k=>Array.from({length:1<<N},(_,i)=>i)
 .filter(i=>Array.from({length:N},(_,j)=>i>>j&1).reduce((u,v)=>u+v,0)===k);
const tri=comb(3),quad=comb(4), pop=i=>pc(Array.from({length:N},(_,j)=>i>>j&1));
let types=[0,0,0,0];
for(let w=0;w<1<<pairs.length;w++){
 const T=Array.from({length:N},()=>Array(N).fill(0));
 pairs.forEach(([i,j],b)=>{if(w>>b&1)T[i][j]=1;else T[j][i]=1;});
 const V=[];
 for(let mask=0;mask<(1<<N)-1;mask++){
  const weights=Array.from({length:N},(_,i)=>1+(mask>>i&1));
  const L=T.map((r,i)=>r.map((a,j)=>i===j?pc(r.map((a,k)=>a*weights[k])):-a*weights[j]));
  const L2=L.map(r=>r.map((_,j)=>pc(r.map((a,k)=>a*L[k][j]))));
  let c=0,f=0;for(let i=0;i<N;i++)for(let j=0;j<N;j++){c+=L2[i][j]*L[j][i];f+=L2[i][j]*L2[j][i];}
  V[mask]=[c,f];
 }
 const rd=(S,d)=>{let z=0;for(let u=S;;u=(u-1)&S){z+=((pop(S)-pop(u))%2?-1:1)*V[u][d];if(!u)break;}return z;};
 const cyc=S=>{const x=Array.from({length:N},(_,i)=>i).filter(i=>S>>i&1);return x.every(i=>pc(x.map(j=>T[i][j]))===1);};
 for(let s of tri)if(mod(rd(s,0),6)!==(cyc(s)?3:0))throw ["triangle",w,s];
 for(let s of quad){
   const c=tri.filter(a=>(s&a)===a&&cyc(a));
   let k=c.length===2?3:0;
   if(c.length===1){
     const v=Math.log2(s^c[0]);
     k=pc(T[v].filter((_,i)=>c[0]>>i&1))===3?1:2;
   }
   types[k]++;
   if(mod(rd(s,1),24)!==[0,0,12,16][k])throw ["quad",w,s,k];
 }
}
console.log({triangleChecks:(1<<pairs.length)*tri.length,types});
```
