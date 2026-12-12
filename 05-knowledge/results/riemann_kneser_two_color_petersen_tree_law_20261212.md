# Two marked colors expose a literal Petersen block in the 35-line carrier

In the [physical Kneser carrier KG(7,3)](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84), an edge color is the unique neighbor omitted by its two disjoint triples. Weight two colors by s,t and the other five by one, and put u=s+t and v=st. The exact tree polynomial is
```
τ(s,t) = 2^6 · 5^3 · (v+3u) · (9v+7u+5)^4 · (3v+7u+8)^5.
```
It specializes to the [one-color law](https://github.com/eliottcassidy2000/math/commit/0a2df117e8986d27ac451cce7dd30ea9344c8889). The compact calculation uses an actual Petersen adjacency on the five unmarked objects, not an analogy of spectra.

## The marked matrix

Group the triples by whether they contain neither mark, only the first, only the second, or both. Their sizes are 10,10,10,5. Index the first group by complementary pairs of the five remaining objects, the middle two by their pairs, and the last by its singleton. Choose the labels of the two middle groups so their matching edges to the first have weights s and t respectively. Then the first group meets the last by pair–singleton incidence M. The two middle groups meet by disjointness of pairs, the Petersen adjacency P, while the first group meets each middle group by the corresponding pair matching. There are no other edges.

The last Laplacian block is 4I. Eliminating it gives a symmetric block matrix on the three pair spaces, with blocks
```
S = [ (u+7/4)I+P/4−J₁₀/4   −sI        −tI
              −sI             (s+3)I     −P
              −tI              −P        (t+3)I ],
```
where MMᵀ=I+J₁₀−P and J₁₀ is all ones. The Petersen bands have eigenvalues 3,−2,1 with dimensions 1,4,5. On the span of pair sums from zero-sum weights on the five objects, disjoint pairs give −2 times the old sum; on its orthogonal complement together with constants excluded, the identity for MMᵀ gives eigenvalue 1. The first diagonal term of S in the three bands is u,u+5/4,u+2, respectively. The constant-band 3×3 Laplacian has all cofactors F₀=v+3u. The nonconstant block determinants are (5/4)F₁ and 2F₂, where F₁=9v+7u+5 and F₂=3v+7u+8. For s,t nonnegative and not both zero the full tree cofactor, deleting a vertex in a pair block, is 4^5 times the Schur cofactor. On the 30-dimensional Schur matrix this cofactor uses the product of the nonzero eigenvalues divided by 30, so the constant-band contribution is 3F₀/30. This gives τ. The formula at both weights zero follows by continuity, or by the two disconnected vertex groups.

## An exact two-color law

In a uniform spanning tree, the two marked edge counts have the joint generating function τ(s,t)/τ(1,1). This is the sum of ten independent binary pairs with probabilities in order (00,10,01,11):
```
(0,3,3,1)/7       one pair
(5,7,7,9)/28      four pairs
(8,7,7,3)/25      five pairs
```
These are distributional factors, not ten independent physical edges. Every spanning tree uses at least one of any two colors, since τ(0,0)=0 for that pair. In particular a tree misses at most one of the seven colors, and the probability it misses a color is exactly 7(9/35)^5: the seven single-color omission events are disjoint and their probabilities are equal.

## Odd-primary critical groups

For nonnegative integer weights not both zero, at every p≥7 the p-primary factors have exponents
```
v_p(F₀) once; v_p(F₁) four times; v_p(F₂) five times,
```
discarding zero exponents. Indeed the three Petersen band projectors split integrally at those primes. The constant-band block has a unit off-diagonal −3, and its cofactor F₀ is its only remaining finite Smith factor. Each other 3×3 block has at least two unit pivots. To verify the latter, if its rank fell to one modulo p with Petersen eigenvalue μ∈{−2,1}, its minors would give (s+3)(t+3)=μ² and st+3t+μs=st+3s+μt=0. Thus s=t=z, with z=−μ−3 (z=0 is excluded). Rank one then requires μ(2z+a)+z²=0 where a=5/4 or 2. The values are 5/2 and 10, neither zero at p≥7.

Here is a fixed **size-six Smith read** that also gives the exact groups at 3 and 5, including singular choices of weights. For each listed pair (T,J) substitute those matrices for P,J₁₀ in the displayed S block, using identity matrices of matching size, and take the torsion in its cokernel. The total is the direct sum with the listed repeat counts.
```
p=3: ([3],[10]) once;
     ([[-2,1],[0,1]], zero₂) four times;
     ([1],[0]) once.

p=5: ([[-2,1],[0,3]], [[0,2],[0,10]]) once;
     ([-2],[0]) three times;
     ([1],[0]) five times.
```
The reason is integral gluing. At 3 the constant band splits off since 10 is a unit. On the mean-zero part, P has roots −2 and 1 whose difference has valuation one. The residue rank of P−I is four: on mean-zero vectors this map is −MMᵀ, and M and Mᵀ retain the indicated rank-four mean-zero maps (pair sums detect all five coordinates since 2 is a unit). By the [two-root lattice basis](https://github.com/eliottcassidy2000/math/commit/0a2df117e8986d27ac451cce7dd30ea9344c8889), this gives four glued pairs. At 5 the eigenvalue 1 splits off; the other two bands are the integral image of M because MᵀM=3I+J₅ is invertible there. On that image P+2I corresponds to J₅, of mod-5 rank one, giving one glued pair, and J₁₀=2(P+2I) on the whole image. In the two-root basis a glued pair has the two eigenvalues on its diagonal and a unit off-diagonal, which can be normalized to 1. Elimination of 4I is integral at both primes. This small read does not claim a corresponding binary classification for two marked colors.

## Archive connections

- [Tournament matching flips and the Petersen spectrum](https://github.com/eliottcassidy2000/math/commit/840b21301952ed72a74556772c810f88d55b4380) use disjointness of pairs on five labels. Here exactly that physical operator sits between the two singly marked charts of the seven-label triple carrier.
- [A split-prime mixed clock seam](https://github.com/eliottcassidy2000/math/commit/b4051f965686d26a9b345ed40d29691bf1e2c47d) distinguishes rational bands from integral mixed-power factors; here the two bad odd primes have four versus one glued pairs, before any weights are substituted.
- [The minimum CRT modulus for the 106-site Gilbreath union](https://github.com/eliottcassidy2000/math/commit/d467092bb55a191794d0cd25d2c41641306d81f0) separates two exact budget markings. In this case the two-color polynomial retains the coupled count instead of collapsing each color separately.

## Exact replay

Verifies the integer determinants and the odd-primary rules on the 35 nonzero pairs of weights in [0,5]². The block proof handles arbitrary weights.
```js
const masks=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)masks.push((1<<i)|(1<<j)|(1<<k));
function lap(t,s) {
 const n=masks.length,C=masks.map(()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(masks[i]&masks[j])){
  const p=!(64&(masks[i]|masks[j]))?t:!(32&(masks[i]|masks[j]))?s:1n;C[i][j]=C[j][i]=-p;C[i][i]+=p;C[j][j]+=p;
 }
 return C.slice(1).map(row=>row.slice(1));
}
function padic(M,p,e){
 const r=[],P=BigInt(p);let A=M.map(row=>row.slice()),mod=P**BigInt(e);
 while(A.length&&mod>1n){
  A=A.map(row=>row.map(x=>(x%mod+mod)%mod));let a=0;
  function inv(x){let r=mod,s=(x%mod+mod)%mod,u=0n,v=1n;while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return(u%mod+mod)%mod;}
  for(;a<A.length;a++){
   let ii=-1,jj=-1;
   for(let i=a;i<A.length&&ii<0;i++)for(let j=a;j<A.length;j++)if(A[i][j]%P){ii=i;jj=j;break;}
   if(ii<0)break;
   [A[ii],A[a]]=[A[a],A[ii]];for(const row of A)[row[jj],row[a]]=[row[a],row[jj]];
   const q=inv(A[a][a]);
   for(let i=a+1;i<A.length;i++){
    const s=A[i][a]*q%mod;if(!s)continue;
    for(let j=a+1;j<A.length;j++)A[i][j]=(A[i][j]-s*A[a][j])%mod;
    A[i][a]=0n;
   }
  }
  r.push(a);A=A.slice(a).map(row=>row.slice(a).map(x=>x/P));mod/=P;
 }return r;
}function det(M){
 const A=M.map(r=>r.slice()), n=A.length;let q=1n;
 for(let k=0;k<n-1;k++){
  const v=A[k][k]; if(v===0n)throw Error("zero pivot");
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){const z=v*A[i][j]-A[i][k]*A[k][j];if(z%q)throw Error("Bareiss");A[i][j]=z/q;}
  q=v;
 }return A[n-1][n-1];
}
function v(n,p){let e=0;while(n%p===0n){n/=p;e++;}return e;}
function Sblock(T,J,s,t){
 const n=T.length,M=Array.from({length:3*n},()=>Array(3*n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const d=BigInt(i===j),a=BigInt(T[i][j]),b=BigInt(J[i][j]);
  M[i][j]=(4n*(s+t)+7n)*d+a-b;
  M[i+n][j+n]=4n*(s+3n)*d;M[i+2*n][j+2*n]=4n*(t+3n)*d;
  M[i][j+n]=M[i+n][j]=-4n*s*d;M[i][j+2*n]=M[i+2*n][j]=-4n*t*d;
  M[i+n][j+2*n]=M[i+2*n][j+n]=-4n*a;
 }return M;
}
const types3=[[[[3]],[[10]],1],[[[-2,1],[0,1]],[[0,0],[0,0]],4],[[[1]],[[0]],1]];
const types5=[[[[-2,1],[0,3]],[[0,2],[0,10]],1],[[[-2]],[[0]],3],[[[1]],[[0]],5]];
function valu(a,p,e){return padic(a,p,e).flatMap((n,i)=>i?Array(n).fill(i):[]);}
const primes=[];for(let p=2;p<=311;p++)if(primes.every(q=>p%q))primes.push(p);
for(let s=0n;s<=5n;s++)for(let t=0n;t<=5n;t++)if(s+t){
 const L=lap(t,s),u=s+t,w=s*t, f=[w+3n*u,9n*w+7n*u+5n,3n*w+7n*u+8n];
 const D=2n**6n*5n**3n*f[0]*f[1]**4n*f[2]**5n;
 if(det(L)!==D)throw Error("det");
 for(const q of primes.slice(1))if(D%BigInt(q)===0n){
  const p=BigInt(q), a=(q===3||q===5)?
    (q===3?types3:types5).flatMap(([T,J,m])=>Array.from({length:m},()=>valu(Sblock(T,J,s,t),p,8)).flat()):
    f.flatMap((b,i)=>b%p===0n?Array([1,4,5][i]).fill(v(b,p)):[]);
  if(String(valu(L,p,8))!==String(a.sort((a,b)=>a-b)))throw Error([s,t,p,a]);
 }
}
```
