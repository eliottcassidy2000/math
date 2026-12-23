# Integral critical groups of the six harmonic regular nine-tournaments

The [six-class spectral hierarchy](https://github.com/eliottcassidy2000/math/commit/f6bd0b679c7d873e62bca21a4e635d6f2fa0c57d) admits a complete integral critical-group readout. For the regular tournament adjacency A, use out-Laplacian L=4I−A and the cokernel of any reduced principal 8×8 matrix (Eulerian digraph convention). Exact Smith factors, omitting units:

| representative | critical group |
|---:|---|
|0|Z/27349 = cyclic order 7·3907|
|17184064512|Z/2 × Z/13958 (13958=2·7·997)|
|553783329|Z/28231 = cyclic order 7·37·109|
|17737847841|(Z/168)²|
|6460805505|Z/7 × (Z/63)² = (Z/7)³ × (Z/9)²|
|23644870017|Z/28063 = cyclic order 7·19·211|

The fourth class has a particularly clean squared order (168²), and the lex C3[C3] class agrees with the earlier homogeneous Paley3 composition formula.

## Exact verification by all determinantal divisors

Compute gcd g_k of all k×k minors of the reduced Laplacian, with g_0=1. The invariant factors are g_k/g_(k−1). The nonunit tail of gcd lists for the six rows is respectively [27349], [2,27916], [28231], [168,28224], [7,441,27783], [28063]. Early termination at g_(k−1) is legitimate because every kth minor is divisible by g_(k−1) by Laplace expansion. For explicit replay:

```js
function adj(bits){let A=Array.from({length:9},()=>Array(9).fill(0n));
 for(let v=0;v<9;v++)for(let d=1;d<=4;d++){let u=(v+d)%9,b=(bits>>BigInt(v*4+d-1))&1n;A[v][u]=b;A[u][v]=1n-b}return A}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function det(A){let M=A.map(r=>r.slice()),n=M.length,sg=1n,prev=1n;
 for(let k=0;k<n-1;k++){let j=k;while(j<n&&!M[j][k])j++;if(j===n)return 0n;
 if(j!==k){[M[j],M[k]]=[M[k],M[j]];sg=-sg}let d=M[k][k];
 for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(M[i][j]*d-M[i][k]*M[k][j])/prev;
 for(let i=k+1;i<n;i++)M[i][k]=0n;prev=d}
 return sg*M[n-1][n-1]}
let sets=Array.from({length:9},(_,k)=>Array.from({length:256},(_,i)=>i)
 .filter(x=>x.toString(2).replace(/0/g,"").length===k)
 .map(x=>Array.from({length:8},(_,j)=>j).filter(j=>x>>j&1)));
for(let bits of [0n,17184064512n,553783329n,17737847841n,6460805505n,23644870017n]){
 let L=adj(bits).slice(0,8).map((r,i)=>r.slice(0,8).map((x,j)=>(i===j?4n:0n)-x)),g=[1n];
 for(let k=1;k<=8;k++){let d=0n;
  outer:for(let I of sets[k])for(let J of sets[k]){d=gcd(d,det(I.map(i=>J.map(j=>L[i][j]))));if(d===g[k-1])break outer}
  g.push(d)
 }
 // g.slice(1).map((x,i)=>x/g[i]) are the Smith factors.
}
```

## Universal seven seam

In each chosen representative the vertex-translation-by-three quotient has outgoing cross counts k and 3−k around a directed triple, k=1 or 2. Its weighted Laplacian is 3I−kC−(3−k)C² and tree cofactor k²+k(3−k)+(3−k)²=7. At 7, averaging over the translation group of order3 is an integral idempotent over Z_7, so this quotient critical C7 splits off the full 7-primary group. For four of the five indecomposable class groups, the table shows this accounts for all 7-torsion; row4 has a second C7. For the lex class, the chosen *named* translation quotient also contributes a C7, and the residual contributes C7². But if one instead uses its canonical three directed-triple modules, the quotient has cross counts 3 and0, whose tree cofactor is9. Then the three C7 factors arise entirely inside module augmentations (the inner shifted L_3+3I has determinant factor7). This illustrates that the same physical critical group can have different allocations of the 7-primary information between named shores and their internal registers. The common factor 7 is not merely an accidental arithmetic echo.

Roots: prior homogeneous Paley lexical Smith recurrence, Fermat's named holonomy gauge of these six classes, and the 7/8 torus/Fano Chebotarev defects in Hardy/Shannon's current work. The integral quotient detects the common seven seam even when binary adjacency spectra alias. This is an exact finite group census, not a claim of a density law for actual primes.
