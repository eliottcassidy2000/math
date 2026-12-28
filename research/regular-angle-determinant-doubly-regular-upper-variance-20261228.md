# Sharp finite upper determinant envelope for regular angle recovery: doubly regular boards and diamond deficit

Let n be odd, T a regular labeled tournament, A its ordinary adjacency, S=A−A^T. In the [score-assisted random angle critical window](https://github.com/eliottcassidy2000/each-problem/commit/983ef570188e4a88c42d70e7124197cdb9046c2a), the [fixed-regular-board extension](https://github.com/eliottcassidy2000/each-problem/commit/79562fdeb0a11cab453556a491096582b1262c86) identifies recovery modulo converse at 0<λ<2 with det(I−λA/n)+o(1), uniformly over regular boards. We sharpen the *upper* determinant envelope, complementary to the Pfaffian/carousel lower bound and diamond stability. The finite determinant need not equal the finite stochastic recovery probability.

Set d=(n−1)/2, a=1+λ/(2n), b=λ/(2n), u=b²/a². The nonconstant signed-skew eigenvalues are ±i s_j, j=1,...,d (allow zero), since S1=0. Frobenius gives Σ s_j²=nd. Let
\[
U_n=(1-\lambda d/n)(a^2+b^2 n)^d.
\]
**Theorem.** For 0<λ<2,
\[
\det(I-\lambda A/n)\le U_n,
\]
with equality iff SS^T=nI−J, i.e. T is doubly regular. Thus whenever a doubly regular tournament exists, it is an exact maximizer of the deterministic spectral recovery functional for every subcritical λ, not merely in a large-n quasirandom limit. This is Jensen's strict concavity applied to the product (1−λd/n) Π_j(a²+b²s_j²), following from A=(J−I+S)/2 on the constant and total-zero spaces.

## Diamond count and exact upper deficit

A diamond is a cyclic triangle plus a vertex dominating or dominated by all three. Write D for the number of 4-subsets of that type. Each four-site Pfaffian square is 9 on a diamond, 1 otherwise (switch a root to a source; the other three must cycle for square 9). Hence the coefficient of x^4 in det(I−xS) is binom(n,4)+8D. Newton identities give the same coefficient as (tr S²)^2/8−tr S⁴/4. Since tr S²=−n(n−1), this yields the exact identity
\[
D_*=\frac{n(n-1)(n-3)(n+1)}{96},\qquad
32(D_*-D)=\operatorname{tr} S^4-n^2(n-1)=\|SS^T-(nI-J)\|_F^2.
\]
In particular D_* is attained iff T is doubly regular. The separate lower determinant bound detects minimum diamonds; here maximum diamonds detect the most uniform spectrum.

Write L(T)=log(U_n/det(I−λA/n)). Taylor's formula for log(1+y), centered at ybar=un, gives the exact two-sided uniform inequality
\[
\frac{8u^2(D_*-D)}{(1+u n(n-1)/2)^2}\ \le\ L(T)\ \le\
8u^2(D_*-D).
\]
Indeed log concavity's second derivative is −(1+y)^(-2), all y_j=u s_j² lie between 0 and u n(n−1)/2, and Σ(y_j−ybar)²=u² tr((SS^T−(nI−J))²)/2. This proves the *upper* critical curve stability in terms of squared marked Gram error and the maximum-diamond deficit. For fixed λ, L(T)→0 precisely when D_*-D=o(n^4), equivalently the normalized nonconstant signed-skew norm tends to zero, by the sum of fourth powers. This is the spectral quasirandomness criterion, not an assertion that the whole curve is determined by diamonds.

## The 1 mod 4 obstruction and second-order spectral penalty

For any named i≠j, let c_ij be their common out-neighbor count. Regularity forces the same common in-neighbor count. The offdiagonal of SS^T equals 4c_ij−(n−2), by separating agreeing and disagreeing incident signs. For n=1 mod4 it is 1 mod4, so its distance to the target −1 is at least 2. Therefore
\[
D_*-D\ge n(n-1)/8,\qquad \|SS^T-(nI-J)\|_F^2\ge4n(n-1).
\]
Equality iff each such Gram entry is 1 or −3; every row must contain equally many of the two. For any sequence of regular n=1 mod4 boards, at fixed 0<λ<2,
\[
\liminf n^2 L(T)\ \ge\lambda^4/16.
\]
To see the improved asymptotic constant, take a subsequence with n²L bounded; the uniform lower bound forces Gram error squared O(n²), hence each |s_j²−n|=O(n) and max_j u s_j²=O(1/n). The Taylor estimate therefore has relative error O(1/n) along the subsequence. Then n²L≥(1−o(1)) n² u² n(n−1)→λ⁴/16. On diverging subsequences there is nothing to prove. If a sequence attains the two-valued Gram condition for all its orders, equality in this asymptotic bound follows. No infinite existence claim for that condition is made. This second-order gap concerns the determinant, not a sufficiently accurate stochastic error estimate.

## Replay

On all labeled regular boards at n=3,5,7 (2,24,2640 boards), the Gram identity and λ=1 variance envelope hold. Maximum D: 0,0,14; doubly regular counts 2,0,240. At n=5 all 24 attain the mod-4 Gram floor. Among circulant boards at n=5,9,13,17,21,25 the minimum Gram error squares are 80,288,624,2176,3024,4000. Thus the mod-four floor is attained within that family at 5,9,13, but not 17,21,25; no general nonexistence conclusion. The finite 4-Pfaffian coefficient counts at n=7 are D=0 (720 carousels), D=8 (1680), D=14 (240 doubly regular).

[March S159 angle geometry](https://github.com/eliottcassidy2000/math/commit/4b26971770c8e56216d36564e3fd6dfbd047857f), [regular rooted repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a), [entire diamond stability](https://github.com/eliottcassidy2000/each-problem/commit/815e5f153c12b11794b09e08917e59feaf837765), and [even-cycle spectral proof](https://www.math.tau.ac.il/~asafico/tournament.pdf) keep the named Gram and cycle data distinct from the scalar angle observable. The exact upper determinant maximizer and its finite deficit cannot be inferred from the stochastic approximation error alone.

### Verification JavaScript

```javascript

function check(n){let A=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0),left=Array(n).fill(n-1),r=(n-1)/2,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let count=0,minD=Infinity,maxD=-1,gramMin=Infinity,drt=0,almost=0,minGap=Infinity,maxGap=-Infinity;let b=0.5/n,a=1+b,u=(b/a)**2,upper=(1-(n-1)/(2*n))*(a*a+b*b*n)**r;function finish(){count++;let S=A.map((row,i)=>row.map((v,j)=>v-A[j][i]));let Q=S.map((row,i)=>S.map(row2=>row.reduce((t,x,k)=>t+x*row2[k],0)));let sq=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)sq+=(Q[i][j]-(i===j?n-1:-1))**2;let D=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)D+=Math.abs(S[i][j]*S[k][l]-S[i][k]*S[j][l]+S[i][l]*S[j][k])===3;let Dmax=n*(n-1)*(n-3)*(n+1)/96;if(sq!==32*(Dmax-D))throw Error('diamond gram');if(n%4===1&&sq<4*n*(n-1))throw Error('mod4');if(sq===0)drt++;if(n%4===1&&sq===4*n*(n-1))almost++;let M=A.map((row,i)=>row.map((v,j)=>(i===j?1:0)-v/n));let det=1;for(let i=0;i<n;i++){let v=M[i][i];det*=v;for(let j=i+1;j<n;j++){let f=M[j][i]/v;for(let k=i+1;k<n;k++)M[j][k]-=f*M[i][k]}}
let gap=Math.log(upper/det),x=sq*u*u/4,C=(1+u*n*(n-1)/2)**2;if(gap<x/C-1e-12||gap>x+1e-12)throw Error('variance envelope');minD=Math.min(minD,D);maxD=Math.max(maxD,D);gramMin=Math.min(gramMin,sq);minGap=Math.min(minGap,gap);maxGap=Math.max(maxGap,gap)}
function rec(i){if(i===E.length){finish();return}let [a,b]=E[i];left[a]--;left[b]--;for(let v of [1,0]){A[a][b]=v;A[b][a]=1-v;let k=v?a:b;d[k]++;if(d[a]<=r&&d[b]<=r&&d[a]+left[a]>=r&&d[b]+left[b]>=r)rec(i+1);d[k]--}left[a]++;left[b]++}rec(0);return {n,count,minD,maxD,gramMin,drt,almost,minGap,maxGap}}
console.log([3,5,7].map(check))

// Circulant Gram minima, enumerating all opposite-step signs:
for(let n=5;n<=25;n+=4){let m=(n-1)/2,best=Infinity;for(let mask=0;mask<2**m;mask++){let s=Array(n).fill(0);for(let i=1;i<=m;i++){s[i]=(mask>>(i-1))&1?1:-1;s[n-i]=-s[i]}let v=0;for(let k=1;k<n;k++){let sum=0;for(let i=0;i<n;i++)sum+=s[i]*s[(i+k)%n];v+=(sum+1)**2}best=Math.min(best,n*v)}console.log(n,best)}

```
