# Crossed pure–mixed crown edits have an exact two-factor law

For the anonymous strict crown on K sites and m colors, let S(a,b) be 1 when a_i+b_i≤K for every i, and 0 otherwise. Assume K≥4 and m≥3. Put r=mK and D=mK(K+1)/2−K². Start with any signed modification W on the entire pure–pure corner, and write D'=D+sum(W). In addition take two cells, one in each off-diagonal block:
```
(mixed row a, pure column b), weight u;
(pure row c, mixed column d), weight v.
```
For nonzero integers u,v, the full matrix has rank **r+1**. Its nonzero Smith entries are r−1 initial units, then
```
g = gcd(D',u,v),   |uv|/g.
```
In particular two crossed Boolean toggles kill the torsion **and** add one rational direction. This is different from one mixed–mixed toggle (which adds a direction and retains torsion) and one pure–mixed toggle (which kills torsion without adding rank). At eight sites and three colors, starting from factor 44, weights 6 and 9 give factors **1,54**; after a pure-corner shift of 1 they give **3,18**. Separate edits can trade the spread of torsion even though their product is fixed.

## Proof

Use the split integral marginal coordinates of the [single-cell trichotomy](https://github.com/eliottcassidy2000/math/blob/b4a1ab4b030cfd07cdc24b68d00cd33ea3307fbe/research/weil-gilbreath-crown-single-cell-smith-trichotomy.md). A pure basis vector lies in the old saturated marginal core, while a mixed axis projects primitively onto its free complement. Put the mixed row and column axes on one extra position each, and clear their core parts by adding multiples of the old zero row or column. This leaves every pure vector and the old marginal core unchanged. Thus only the following bordered block can be nonzero after the edits:
```
[A, v x]
[u y, 0]
```
where A is the r-dimensional strict marginal core after W, x is the pure row vector at c written as a column, and y is the pure column covector at b.

By the [pure-corner sum law](https://github.com/eliottcassidy2000/math/blob/34e91285917a316559239d232ee72cd3a7fbdbb7/research/hadamard-gilbreath-crown-extreme-corner-torsion-tuning.md), for every integer t the absolute determinant of A+txy is |D'+t|. Its determinant is linear in t, so y adj(A) x is ±1, even at D'=0. The bordered determinant is therefore ±uv.

Integrally reduce A to diag(I_(r−1),D'), keeping the last diagonal entry signed. If α,β are the last coordinates of x,y, eliminating the first r−1 unit rows and columns leaves a two-by-two matrix with entries D', vα, uβ and an integer multiple of uv. At any prime dividing D', the unit derivative y adj(A)x reduces to ±αβ, so α and β are both units there. This also holds at all primes when D'=0. The gcd of the four entries of the remaining block is therefore exactly gcd(D',u,v). Together with the determinant ±uv this gives the two invariant factors, with all other nonzero factors units.

The proof is integral. The replay checks the predicted ranks in 784 small modular instances, including pure shifts that make D'=0. This concerns edits in the anonymous Boolean support tensor, not a realization of these changes by consecutive prime gaps.

```js
function comp(K,m){if(m===1)return [[K]];return Array.from({length:K+1},(_,i)=>comp(K-i,m-1).map(a=>[i,...a])).flat()}
function rank(A,p){let B=A.map(row=>row.map(x=>(x%p+p)%p)),r=0;
 for(let j=0;j<B[0].length;j++){
  let i=B.findIndex((x,n)=>n>=r&&x[j]);if(i<0)continue;
  [B[r],B[i]]=[B[i],B[r]];
  for(let k=r+1;k<B.length;k++)if(B[k][j]){let x=B[r][j],y=B[k][j];for(let l=j;l<B[0].length;l++)B[k][l]=(x*B[k][l]-y*B[r][l]+p*p)%p;}
  r++;
 }return r;
}
let checks=0;
for(let [m,K] of [[3,4],[3,6],[3,8],[4,4]]){
 const A=comp(K,m),P=A.flatMap((x,i)=>x.includes(K)?[i]:[]),Q=A.flatMap((x,i)=>x.includes(K)?[]:[i]),r=m*K,D=m*K*(K+1)/2-K*K;
 const S=A.map(a=>A.map(b=>+a.every((x,i)=>x+b[i]<=K)));
 for(let [a,d] of [[Q[0],Q[1]],[Q.at(-1),Q[0]]])for(let [b,c] of [[P[0],P[1]],[P.at(-1),P[0]]])
 for(let [u,v,w] of [[1,1,0],[1,-1,0],[2,3,0],[6,9,0],[2,6,-D],[6,4,3],[3,9,-D]]){
  const B=S.map(x=>x.slice());B[a][b]+=u;B[c][d]+=v;B[P[0]][P[0]]+=w;
  for(let p of [2,3,5,7,11,13,101]){
   let extra=(u*v)%p?2:((D+w)%p||u%p||v%p?1:0);
   if(rank(B,p)!==r-1+extra)throw Error([m,K,a,b,c,d,u,v,w,p]);
   checks++;
  }
 }
}
console.log(checks);
```
