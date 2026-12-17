# Inverse torsion coordinates give a finite leading-mark staircase

Improve [Lagrange's effective leading-mark cutoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e19db62fae30291418827926266959d636f622d/research/project03-effective-depth-for-leading-mark-stabilization.md). For any prime p, take a jet integral in T and U=log(1+T) through degree N, with first nonconstant U term a_j U^j. Then for each 1≤k≤j,
```
N ≥ pj+p(p−1)k   implies   p^k | a_j.
```
In particular **N≥p²j** suffices for stabilization at p^j, for every p and j. This improves the prior uniform 3p(p−1)j bound. It is not claimed sharp in general. The exact finite stabilization depth for j≤5 and p≥2j from the [marked-block computation](https://github.com/eliottcassidy2000/math/blob/9838baf0831855befd17d070b51430d1072da272/research/project03-leading-mark-height-odd-harmonic-law.md) is j+(2j−1)(p−1) and can be much smaller.

## Directly test the integral descended coefficient

Let H(T) and F(U) be the integral polynomial representatives. Use additive Gauss valuation at T-radius p^(−1/(p−1)); write E=(N+1)/(p(p−1)). As in Lagrange's proof, the zero first N+1 coefficients of H−F(log(1+T)) and the bound v_p(n)≤n/p give Gauss valuation ≥E. All translations T↦ζ(1+T)−1 with ζ^p=1 preserve this closed disk and its logarithm. Averaging over them loses at most one valuation digit. Since averaging keeps precisely exponents divisible by p in the integral (1+T)^i basis, the average is G(S) with G integral and S=(1+T)^p−1.

Now pull back by the **inverse torsion coordinate**
```
T=(1+S)^(1/p)−1.
```
The degree-n coefficient of this inverse for n≥1 has valuation −n−v_p(n!), since the remaining numerator factors after extracting p^(−n) are units. At any S-radius with additive parameter c>p/(p−1), its Gauss valuation is at least 1/(p−1), by v_p(n!)≤(n−1)/(p−1), and the series actually converges there. Thus this substitution does not degrade the lower bound E−1 on the error. Formally log(1+T)=log(1+S)/p. Let c decrease to p/(p−1) in the resulting coefficient bound; no convergence assumption at the boundary is needed. Directly at grade j in S we get
```
v_p([S^j]G − a_j/p^j) ≥ E − 1 − jp/(p−1).
```
There is no contamination from lower degrees: F starts at grade j and log(1+S) has linear coefficient 1. If v_p(a_j)<j, the left side is exactly v_p(a_j)−j since [S^j]G is integral. Therefore v_p(a_j)≥E−1−j/(p−1) unless it is already ≥j. If N≥pj+p(p−1)k the right side is strictly greater than k−1; integer valuation gives the claimed staircase. The attained local ideal at the final threshold remains p^j, using S^j as an integral mover in the two frames.

## Exact small-prime stress test

The first depth attaining valuation j was computed in the Artin–Hasse grade block, including its higher Y powers when they enter. The local leading-mark index is the negative Smith mass of the full block minus that after deleting its first named column. Because the marked ideal is monotone in N and never stricter than p^j, the first passing depth is its stabilization threshold.

| p | j=1 | j=2 | j=3 | j=4 | j=5 |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 5 | 7 | 11 | 13 |
| 3 | 3 | 8 | 13 | 18 | 23 |
| 5 | 5 | 14 | 23 | 24 | 41 |
| 7 | 7 | 20 | 33 | 46 | 47 |

In these cases the first possible low-shell threshold j+(2j−1)(p−1) is still an upper bound, sometimes not sharp after higher Artin–Hasse terms arrive. Whether it holds uniformly is a specific next test. The all-prime theorem here is the weaker but proven p²j bound.

The [critical-radius Fermat chart](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/absolute_fermat_wild_chart_and_different_20261210.md) supplies the model for using the binomial inverse on the right disk. The [factorial-fixed-divisor root clusters](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/riemann_factorial_fixed_divisor_p_adic_root_clusters_20261210.md) likewise use Gauss valuation for an analytic bound and integral coefficients for the final discrete threshold. The [elliptic full-torsion alias](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/fermat_elliptic_full_torsion_tower_reversal_alias_mixed_clock_20261211.md) is a scope check: preserving a torsion filtration is not by itself a global arithmetic comparison.

## Exact finite replay of the table

```js
function val(x,p){if(!x)return Infinity;let i=0;while(x%p===0n){i++;x/=p;}return i;}
function inv(a,m){let b=m,x=0n,y=1n;while(b){let q=a/b;[a,b]=[b,a%b];[y,x]=[x,y-q*x];}if(a!==1n)throw Error("not unit");return (y%m+m)%m;}
function budget(p,J,N){
 const s=p-1, h=1+Math.floor((N-J)/s),P=BigInt(p),sh=h,mod=P**BigInt(4*h+20),A=Array.from({length:h},(_,i)=>Array(h).fill(0n));
 let term=[1n];for(let e=1,pp=p;1+(pp-1)/s<=h;pp*=p,e++){const k=(pp-1)/s;while(term.length<=k)term.push(0n);term[k]=P**BigInt(k-e);}
 let B=Array(h).fill(0n);B[0]=1n;
 for(let j=0;j<J+(h-1)*s;j++){
  const U=Array(h).fill(0n);for(let k=0;k<term.length;k++)if(term[k])for(let t=0;t+k<h;t++)U[t+k]=(U[t+k]+term[k]*B[t])%mod;B=U;
  if(j+1>=J&&(j+1-J)%s===0){
   const c=(j+1-J)/s;for(let k=0;k+c<h;k++)A[k+c][c]=B[k]*P**BigInt(sh-k)%mod;
  }
 }
 function sum(omit){const D=A.map(x=>x.slice(omit));let w=0;
 for(let k=0;k<h-omit;k++){
  let ii=k,jj=k;for(let i=k;i<h;i++)for(let j=k;j<h-omit;j++)if(val(D[i][j],P)<val(D[ii][jj],P))[ii,jj]=[i,j];
  [D[k],D[ii]]=[D[ii],D[k]];for(let i=k;i<h;i++)[D[i][k],D[i][jj]]=[D[i][jj],D[i][k]];
  const t=val(D[k][k],P);if(t===Infinity)throw Error("precision");
  w+=Math.max(0,sh-t);const pow=P**BigInt(t),U=inv(D[k][k]/pow,mod/pow);
  for(let i=k+1;i<h;i++){let f=D[i][k]/pow*U%(mod/pow);for(let j=k+1;j<h-omit;j++)D[i][j]=(D[i][j]-f*D[k][j]+mod*mod)%mod;}
 }
 return w;}
 return sum(0)-sum(1);
}
const expected=[[2,5,7,11,13],[3,8,13,18,23],[5,14,23,24,41],[7,20,33,46,47]];
for (const [i,p] of [2,3,5,7].entries()) {
  const first=[];
  for(let j=1;j<=5;j++){
    let N=j;
    for(;N<=p*p*j;N+=p-1) if(budget(p,j,N)===j)break;
    first.push(N);
  }
  if(String(first)!==String(expected[i]))throw Error([p,first]);
  console.log(p,first);
}
```
