# Exact Ferrers variance and the diagonal agreement kernel

Let U be a uniform strict upper triangular n×n tile over F_Q, and let each strict lower fill be uniform. Fix a diagonal d with all entries nonzero. Define K_d(U) to be the expected kernel size of the completed tile given U. For integer a let

    C_d(n,a) = Q^a/(Q−1) · [K_d(U)−(2−Q^-a)].

Thus a=n/2 is the even correction and a=(n+1)/2 is the odd correction. The full finite-board variance is
     
    Var(C_d(n,a)) = Q^(2a−n) [
       n−1 − (Q+2)(1−Q^(1−n))/(Q−1)
           + (n−1)(Q+1+(Q−1)n)Q^-n ].

In particular the even variance is n−2−3/(Q−1)+o(1), refining the O(1) error of the [inverse-moment result](slack_seminar_ferrers_histogram_inverse_moment_fluctuation_20261210.md). The odd variance is Q times the same expression at odd n. The exact covariance for two diagonals d,e on the *same* upper tile is

    Cov(C_d,C_e) = Var(C_d)
       − Q^(2a−2n) Σ_{1≤i<n, d_i≠e_i} (Q^(n−i)−1)(Q^i−Q).

Every interior diagonal agreement is worth asymptotically one unit of even covariance, but the first site has no effect and the last site contributes nothing. If d and e disagree everywhere, the normalized covariance Cov(C_d,C_e)/Q^(2a−n) tends to −1/(Q−1), not zero. More generally, if the fraction of matching sites tends to ρ, the correlation tends to ρ, with the entire finite correction depending on their locations.

## Count two kernel witnesses over the shared upper tile

For covariance take two independent lower tiles, with the same U and fixed diagonals d,e. Every vector of support at least two has single kernel-witness probability Q^-n under its completed matrix, since each row has a nonzero off-diagonal coefficient. Vectors of support one never pass, and the zero vector contributes no covariance.

For a pair x,y of such vectors let i,j be their first nonzero positions. At rows later than min(i,j), at least one lower tile independently supplies a fresh scalar with nonzero coefficient. Thus shared constraints can occur only on the first min(i,j) rows. If x,y are not globally proportional, their two upper-tail reads at every row before min(i,j) are independent: the tails retain the full vectors. At row min(i,j), a departure from independence occurs exactly when the two nonzero upper tails are proportional. (Neither tail can vanish there because both vectors have support at least two and at least one of their first nonzero coordinates occurs at or after this row.)

Write A_i=Q^(n−i). If i<j and the upper tails are proportional, the two equations are inconsistent: one has the nonzero diagonal term d_i x_i, and the other has zero diagonal term. The number of pairs with smaller first position i across both orders is

    2(Q−1)^2 [A_i−1−(n−i)(Q−1)];

choose the later vector supported after i with at least two nonzero coordinates; choose a nonzero earlier leading coordinate and a nonzero multiple of that later vector as the earlier tail. Such a pair contributes −Q^-2n relative to independence.

Now take i=j and choose x, then a nonzero scalar λ specifying the proportional tail y_>i=λ x_>i. This gives (Q−1)^2(A_i−1) choices before y_i is selected. The possible nonzero leading choices y_i total Q−1. If d_i=e_i the only compatible choice is y_i=λ x_i, giving a globally proportional pair, and all i shared equations then coincide. The ratio of its joint witness probability to Q^-2n is Q^i. All other choices have ratio zero. If d_i≠e_i, the unique compatible choice is y_i=λ d_i x_i/e_i. This pair is not globally proportional, so only the i-th shared equation coincides; its joint probability ratio is Q. All other choices again have ratio zero. Thus the total contribution at each i from equal first positions, after factoring out (Q−1)^2 Q^-2n, is

    (A_i−1)(Q^i−Q+1),  if d_i=e_i;
    (A_i−1),            if d_i≠e_i.

Sum these contributions and the unequal-position ones; all remaining pairs contribute zero. Multiplying by Q^(2a)/(Q−1)^2 gives the stated covariance penalty. For the diagonal variance, the sum reduces by two geometric series and Σ_{i=1}^{n−1}(n−i)=n(n−1)/2 to the displayed formula. In the all-disagree case the normalized sum is Q^-n Σ_i [−A_i+1+2(n−i)(Q−1)], giving the negative limit. For the correlation statement note that each normalized mismatch weight is (1−Q^{-(n−i)})(1−Q^{1−i}), and its difference from one sums to O_Q(1) over i. The proof works over any finite field, not only primes.

## Exact replay

Here the field operations in the replay are taken modulo the prime Q. It enumerates all upper tiles up to size six over F_2 and checks all binary choices of the nonzero diagonal over F_3 through size four. It uses exact integer arithmetic for the covariance comparisons.

```js
const mod=(n,q)=>(n%q+q)%q;
function cov(q,n,d,e){
 const nn=q**n,dim=n*(n-1)/2, N=q**dim, vs=[];
 for(let x=1;x<nn;x++){let a=[],y=x;for(let i=0;i<n;i++){a.push(y%q);y=Math.floor(y/q);}if(a.filter(Boolean).length>=2)vs.push([a,a.findIndex(Boolean)]);}
 let s=0n,t=0n,st=0n;
 for(let k=0;k<N;k++){
  let U=Array.from({length:n},()=>[]),z=k;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){U[i][j]=z%q;z=Math.floor(z/q);}
  let calc=D=>{let r=nn;for(const[x,a]of vs){let ok=true;for(let i=0;i<=a;i++){let v=D[i]*x[i];for(let j=i+1;j<n;j++)v+=U[i][j]*x[j];if(v%q){ok=false;break;}}if(ok)r+=q**(a+1);}return BigInt(r)};
  let a=calc(d),b=calc(e);s+=a;t+=b;st+=a*b;
 }
 const Q=BigInt(q),M=BigInt(N),qN=Q**BigInt(n);
 let pred=0n;for(let i=1;i<n;i++){let A=Q**BigInt(n-i);pred+=(A-1n)*((d[i-1]===e[i-1]?Q**BigInt(i):Q)-Q+1n)-2n*(A-1n-BigInt(n-i)*(Q-1n));}
 if((st*M-s*t)!==pred*M*M*(Q-1n)**2n)throw Error(JSON.stringify([q,n,d,e]));
}
for(let n=2;n<=6;n++)cov(2,n,Array(n).fill(1),Array(n).fill(1));
for(let n=2;n<=4;n++)for(let k=0;k<1<<n;k++)cov(3,n,Array(n).fill(1),Array.from({length:n},(_,i)=>1+(k>>i&1)));
```
