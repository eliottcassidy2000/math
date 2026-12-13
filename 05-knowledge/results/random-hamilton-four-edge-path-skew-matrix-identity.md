# The four-edge Hamilton correction as a skew-matrix identity

Let A be the skew sign matrix of a tournament (A_ij=1 for i→j, A_ji=−A_ij, zero diagonal), and s=A1 its signed score vector. Let P be the sum of the products of the four arc signs over simple undirected four-edge paths, read in either direction (the product does not change under reversal). Then
```
2P = ||As||² − ||A²||_F² − (3n−6)||s||² + 3n(n−1)(n−2).
```
This identifies the single four-edge-block term in the [Hamilton-path Fourier expansion](https://github.com/eliottcassidy2000/math/blob/e027a2e812c4389131a2621418b3c72f584fd23a/research/random_tournament_hamilton_paths_triangle_fourier_expansion_20261213.md). If H is normalized by its uniform expectation, this term is exactly 2P/(n)_4. It is orthogonal to the linear triangle read and to the two-disjoint-wedge read under uniform independent arc signs. Its squared norm is 2(n)_5/(n)_4², asymptotic to 2/n³. This does not assert that other readings at that scale are negligible.

## Count two tails from their shared center

For a center c and tail c→b→a write X_(b,a)=A_cb A_ba, where c,b,a are distinct. Any ordered pair of such tails with disjoint noncenter vertices gives one oriented path, and reversing the incoming two-edge tail preserves its sign. Let t_c be total tail weight, B_cv the total over tails containing v, and C_cab the total over tails on the distinct vertices a,b other than c. Then
```
t_c = (As)_c+n−1
B_cv = A_cv s_v+1+(A²)_cv
C_cab = A_ab(A_ca−A_cb).
```
By inclusion–exclusion on the two sets of noncenter vertices, 2P=sum_c[t_c²−sum_v B_cv²+sum_{a<b} C_cab²] with the indicated exclusions. The three summed squares equal, respectively,
```
||As||² −2(n−1)||s||²+n(n−1)²
||A²||_F² +(n−5)||s||²+3n(n−1)−n(n−1)²
n(n−1)²−||s||².
```
Use 1^T A² 1=−||s||², (A²)_cc=−(n−1), and (A³)_vv=0 for the mixed term involving A_cv (A²)_cv. Subtracting gives the identity. For the exact squared norm, (n)_5/2 paths give distinct Fourier supports, each coefficient ±1 in P.

## At regular scores a fourth spectral moment is visible

For a regular tournament, s=0 and ||A²||_F²=tr(A⁴). The 7-vertex carousel with forward steps {1,2,3} gives P=−56, whereas the 7-vertex Paley board with steps {1,2,4} gives P=168, despite identical scores and cyclic-triangle count.

There are also sharp equality conditions for upper bounds on P within the regular locus. Each off-diagonal entry of A² is n−2−4c, where c is the number of common outneighbors of the marked pair. To see this, for i→j the two outgoing lists on the remaining vertices have sizes k−1,k, k=(n−1)/2; hence there are 2c agreeing positions. Each row's off-diagonal entries average 1, since A²1=0. For n=3 mod 4, every such square is at least 1, with equality exactly when every entry is 1. Thus P<=n(n−1)(n−3), with equality exactly at the doubly regular tournaments. For n=1 mod 4, each entry x is 3 mod 4, so x²>=2x+3 with equality at x=−1,3. This gives P<=n(n−1)(n−5), with equality if and only if every entry is −1 or 3; this does not assert existence in every order.

The replay checks every tournament from order 3 through 6, independently enumerating simple paths and exact first and second moments.

```js
function replay(n,w) {
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0,h=0;i<n;i++)for(let j=i+1;j<n;j++,h++){
   A[i][j]=(w>>h&1)?-1:1;A[j][i]=-A[i][j];
 }
 const s=A.map(r=>r.reduce((x,y)=>x+y,0));
 const Norm=v=>v.reduce((u,x)=>u+x*x,0);
 const As=A.map(r=>r.reduce((t,x,i)=>t+x*s[i],0));
 const AA=A.map(r=>s.map((_,j)=>r.reduce((t,x,i)=>t+x*A[i][j],0)));
 let sum=0;function paths(mask,end,sgn,left){
   if(!left){sum+=sgn;return;}
   for(let j=0;j<n;j++)if(!(mask>>j&1))paths(mask|(1<<j),j,sgn*A[end][j],left-1);
 }
 for(let i=0;i<n;i++)paths(1<<i,i,1,4);
 const m=Norm(As)-Norm(AA.flat())-(3*n-6)*Norm(s)+3*n*(n-1)*(n-2);
 if(sum!==m)throw Error(JSON.stringify({n,w,sum,m}));
 return sum/2;
}
for(let n=3;n<=6;n++) {
 const lim=1<<(n*(n-1)/2);let sum=0,ss=0;
 for(let m=0;m<lim;m++) {const x=replay(n,m);sum+=x;ss+=x*x;}
 const nu=n*(n-1)*(n-2)*(n-3)*(n-4)/2;
 if(sum || ss/lim!==nu)throw Error("moment");
 console.log(n,nu);
}
```
