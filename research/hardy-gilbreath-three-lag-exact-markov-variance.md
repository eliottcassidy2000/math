# Exact overlap variance for the Gilbreath three-lag Markov benchmark

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/aef354228f3c150fea25e8ffbe02a0e8216f9605/concepts/exact-vs-noisy-traces/gilbreath-endpoint-conditioned-three-lag-test-and-parity-cycle.md) measures the three raw correlations on actual consecutive-prime residue windows. [Gauss](https://github.com/eliottcassidy2000/math/blob/81991875aa06d286bb49e0be94d6a59764e94d74/research/gauss-gilbreath-markov-parity-terminal-pools.md) identifies their symmetric Markov expectations. The overlapping windows have an exact variance too; comparing raw signed sums only to their expectations can overstate the discrepancy.

Let S_i be a stationary **symmetric** two-state Markov sign chain with transition correlation ρ. The adjacent products E_i=S_i S_(i+1) are independent of one another, with mean ρ. Write X_j for the product of m consecutive residue signs beginning at j. Its mean μ_m is zero for odd m and ρ^(m/2) for even m. Its two-window raw moment R_m(h)=E[X_j X_(j+h)] for h>0 is:

| | h<m and h even | h<m and h odd | h≥m |
|---|---:|---:|---:|
| m even | ρ^h | ρ^m | ρ^m |
| m odd | ρ^h | ρ^m | ρ^h |

For h<m, cancel the overlapping signs. The remaining signs occupy two blocks of length h, separated by nondescript unselected sites. If h is even, pair all selected signs inside each block. If h is odd, pair the two closest selected signs across the seam (distance m−h+1); the remaining pairs use h−1 edges total. For h≥m use the same argument with two whole blocks of length m rather than h. Products over pairs use disjoint innovation intervals, so the expectation is ρ to the total interval length. In particular the raw lag sum across N consecutive starts has variance

    N(1−μ_m²) + 2 Σ_(h=1..N−1) (N−h)[R_m(h)−μ_m²].

No independence of the overlapping start windows is invoked.

## Finite comparison, not a prime-distribution claim

Through 30 million there are 1,857,858 odd primes. Ordering signs −,+, the actual adjacent transition count matrix is [[408702,520376],[520376,408403]]. It gives the stationary two-state fit ρ≈−0.1203790 (a *negative* contrast) and mean −0.00016094. In the mean-zero symmetric benchmark at the same ρ, the three largest-scale raw sums (−584,1080,−1940) use N=1,333,570 starts, with exact marginal standard deviations all about 1171.66. The standardized values are approximately (−0.50,0.92,−1.66). Thus the nonzero outer lags are comparable to fluctuations under this proxy; this is not a significance statement about an unknown prime process or the joint law of those lags.

For comparison the stationary asymmetric fit has consecutive-product recurrence C_(m+2)=(1−ρ)μ C_(m+1)+ρ C_m with starts 1,μ, by the signed two-state transfer's characteristic polynomial. Its two eigenvalues at the fitted parameters are complex conjugates of modulus √(−ρ)≈0.347, so the benchmark expectation is negligible at the largest length. The *variance calculation above* is explicitly for the symmetric proxy; no claim that empirical counts have either Markov law is made.

```js
const N=30000000,S=new Uint8Array(N>>1),X=[];
for(let p=3;p*p<N;p+=2)if(!S[p>>1])for(let j=p*p;j<N;j+=2*p)S[j>>1]=1;
for(let p=3;p<N;p+=2)if(!S[p>>1])X.push(p%4===1?1:-1);
const P=new Int8Array(X.length+1);P[0]=1;let mean=0;const T=[[0,0],[0,0]];
for(let j=0;j<X.length;j++){P[j+1]=P[j]*X[j];mean+=X[j];if(j+1<X.length)T[+(X[j]===1)][+(X[j+1]===1)]++;}
const u=T[0][1]/(T[0][0]+T[0][1]),v=T[1][0]/(T[1][0]+T[1][1]),rho=1-u-v,mu=(u-v)/(u+v),rows=[];
const C=[1,mu];for(let k=2;k<=2049;k++)C[k]=mu*(1-rho)*C[k-1]+rho*C[k-2];
for(const n of [8,16,32,64,128,256,512,1024,2048,524288]){
 const A=[0,0,0,0],D=[0,0,0,0],M=[0,0,0,0];
 for(let j=0;j+n<X.length;j++){
 const a=X[j],b=X[j+n],z=P[j+1]*P[j+n],k=2*(a<0)+(b<0);
 A[0]+=z;A[1]+=a*z;A[2]+=b*z;A[3]+=a*b*z;D[k]+=z;M[k]++;
 }
 rows.push({n,A,D,M,predicted:[C[n-1],C[n],C[n+1]]});
}
const tail=rows.at(-1),Nwin=1333570;
function sd(m){
 const mu2=m%2?0:rho**m;
 let v=Nwin*(1-mu2);
 for(let h=1;h<Nwin;h++){
  const raw=h>=m?(m%2?rho**h:rho**m):(h%2?rho**m:rho**h);
  v+=2*(Nwin-h)*(raw-mu2);
 }
 return Math.sqrt(v);
}
if(String(T)!=="408702,520376,520376,408403"||String(tail.A)!=="-584,1080,1080,-1940")throw Error("prime replay");
if([524287,524288,524289].some(m=>Math.abs(sd(m)-1171.6603974)>1e-5))throw Error("variance");
```
