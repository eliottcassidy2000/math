# Exactly four critical groups at doubly regular order 27

The [two-coordinate Smith reflection](https://github.com/eliottcassidy2000/each-problem/commit/bc3d7d2364b698b60a36c71c3a1978d06aaa32d8) can be sharpened using the skew matrix before any Smith computations. This also gives an exact distribution on [McKay's complete order-27 catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html#).

## A universal even-rank and Schur-square fence

Let S=2A−(J−I) be the integer skew sign matrix of a doubly regular tournament, and reduce modulo any prime p dividing its order n. Then S²=J and S³=0 since S1=0. The Laplacian L satisfies −2L=S+J=S(I+S) in this field. Hence its rank is the rank r of S, and r is even because S is skew over odd characteristic. The reduced Laplacian has the same rank: add all rows into the deleted row and all columns into the deleted column, which isolates a zero row and column by unimodular operations.

The entrywise square S∘S=J−I is invertible over this field, since J²=0. The entrywise square of any rank-r matrix has rank at most binom(r+1,2): factor it as a sum of r rank-one matrices and expand the square as the sum of their pairwise entrywise products. Thus
```
r even, n ≤ r(r+1)/2, r ≤ (n+1)/2.
```
For the last inequality, S³=0 and rank(S²)=1 imply exactly one size-three Jordan block; every other block has size at most two.

At n=27, these bounds force r∈{8,10,12,14}. The reflection law gives (e₀,e₁,e₂,e₃)=(r,14−r,14−r,r−2), so there are at most four groups before reading the catalogue. The common 7-primary factor is (Z/7)^13 by the prime-to-order result of [Pantangi](https://arxiv.org/html/1905.08568); there are no other primes.

## Exact distribution

Scan the 722 lines of the [primary McKay data file](https://users.cecs.anu.edu.au/~bdm/data/drtourn27.txt), interpreting each as the upper triangle in row order. Check the degree and common-out-neighbor equations for every board. Direct mod-27 local Smith elimination agrees with the mod-3 rank and all four predicted patterns.
```
rank       (e₀,e₁,e₂,e₃)       classes   first catalogue line (1-based)
 8         (8,6,6,6)              1            371
10         (10,4,4,8)             4             70
12         (12,2,2,10)          199              2
14         (14,0,0,12)          518              1
```
In particular the rank bound is sharp at both ends, and no smaller rank is possible even without the catalogue. For Paley(27), the sign kernel over F₂₇ is (y−x)^13. The base-3 digits of 13 are 111; Lucas gives eight nonzero binomial terms. The two monomial families have independent evaluation vectors (all degrees below 27), so the kernel has rank exactly eight over F₂₇ and over its base field. Thus the unique minimal catalogue class is Paley.

## Replay

Download the catalogue text above and pass its trimmed lines to this function. The input is the original data, not a recoded subset. A local pivot of valuation k clears its column by division by its unit part modulo 27/3^k; at the selected prime no division by a nonunit is used to clear an entry of smaller valuation.

```js
const certify=(lines)=>{
const mod=(x,q)=>(x%q+q)%q;
const val=x=>x%3?0:x%9?1:x%27?2:3;
function smith(M){const n=M.length,e=[0,0,0,0];M=M.map(r=>r.map(x=>mod(x,27)));
for(let j=0;j<n;j++){
 let a=j,b=j,k=3;
 for(let x=j;x<n;x++)for(let y=j;y<n;y++){const v=val(M[x][y]);if(v<k){a=x;b=y;k=v}}
 if(k===3){e[3]+=n-j;break}
 e[k]++;[M[j],M[a]]=[M[a],M[j]];
 for(let x=0;x<n;x++)[M[x][j],M[x][b]]=[M[x][b],M[x][j]];
 const p=3**k,q=27/p,u=M[j][j]/p;let inv=1;while(inv*u%q!==1)inv++;
 for(let x=j+1;x<n;x++){
 const s=mod(M[x][j]/p*inv,q);
 for(let y=j;y<n;y++) M[x][y]=mod(M[x][y]-s*M[j][y],27);
 }
}
return e;
}
function rank(M){
 M=M.map(r=>r.map(x=>mod(x,3)));let z=0;
 for(let j=0;j<M[0].length;j++){
 let k=z;while(k<M.length&&!M[k][j])k++;
 if(k===M.length)continue;
 [M[z],M[k]]=[M[k],M[z]];
 for(let i=z+1;i<M.length;i++){const s=M[i][j]*M[z][j];for(let l=j;l<M[i].length;l++)M[i][l]=mod(M[i][l]-s*M[z][l],3)}
 z++;
 }
 return z;
}
const hist={},examples={};let i=0;
for(const s of lines){const n=27,A=Array.from({length:n},()=>Array(n).fill(0));let k=0;
if(!/^[01]{351}$/.test(s))throw Error("bad line");
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){A[x][y]=+s[k++];A[y][x]=1-A[x][y]}
for(let x=0;x<n;x++){
if(A[x].reduce((a,b)=>a+b)!==13)throw Error("degree");
for(let y=x+1;y<n;y++)if(A[x].reduce((a,b,j)=>a+b*A[y][j],0)!==6)throw Error("DRT");
}
const L=A.map((r,x)=>r.map((v,y)=>x===y?13:-v));
const M=L.slice(1).map(r=>r.slice(1)),e=smith(M),r=rank(L);
if(r!==e[0]||e[0]!==e[3]+2||e[1]!==e[2])throw Error("Smith");
const key=e.join(",");hist[key]=(hist[key]||0)+1;examples[key]??=i+1;i++;
}
return {hist,examples}
};
```
