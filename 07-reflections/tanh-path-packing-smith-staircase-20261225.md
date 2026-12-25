# The signed Hamilton tanh transform has an exact Smith staircase

Extends the [all-order S25f tanh transform](https://github.com/eliottcassidy2000/each-problem/commit/beee05e302ef5b50ac3df7fdb930ba777ee247a9) and [March S25f coefficient stratification](https://github.com/eliottcassidy2000/math/commit/745d2f9883cfe5fe780a1d374e670b98d86d2dd7). The underlying odd-cycle expansion is the tournament specialization of [Grinberg–Stanley, Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569).

For a tournament on n named sites, define
```
W(r)=sum_permutations product_{adjacent path edges} (S_ij+r),
S_ij=(A_ij-A_ji)/2.
```
Only r^{m-1} with 1<=m<=n and m≡n mod2 occur, by reversal. Define integral normalized coefficients
```
w_m=(2^(n-m)/m!) [r^(m-1)]W(r).
```
Their integrality follows directly by cutting the path at the m-1 selected r-edges, then removing the m! orders of the m disjoint skew blocks. Each other arc contributes an integer ±1 after the power-of-two scaling.

For each even d>=0 let a_d be the ordinary weighted packing coefficient: count vertex-disjoint directed odd cycles with weight 2 per cycle and total deficit d=sum_C(|C|-1). Empty pack a_0=1. Equivalently the ordered-cover polynomial is Q(z)=sum_d a_d z^(n-d).

## Exact transform and Smith form

Define the tangent Bell matrix
```
B(b,m)=b!/m! [u^b] tanh(u)^m.
```
It is integral: the exponential coefficients of tanh are signed integral tangent numbers by the recursion T'=1-T², and the Bell partition expansion divides out the m! orders. It vanishes for b<m or wrong parity and B(b,b)=1. The exact relation is
```
w_m = sum_{b=m,m+2,...,n} B(b,m) 2^(n-b) a_(n-b).
```
To derive it, use the squarefree-site formula E=2tanh(L/2), W coefficient=[x_all]E^m. In L^b, a packing of odd cycles and its uncovered singleton sites has exactly b=n-d blocks, giving [x_all]L^b=b! a_(n-b). Substitute E^m=2^m tanh(L/2)^m and scale. This proves the displayed integral formula.

In either parity class, B is unitriangular and its inverse is the integer Bell matrix for atanh, since composition by tanh and atanh cancels. In particular if B2(b,m)=b!/m![u^b]atanh(u)^m, then
```
2^(n-b) a_(n-b) = sum_{m=b,b+2,...,n} B2(m,b) w_m.
```
(The inverse uses the nonnegative block weights (j-1)! at odd j.) Thus the Smith factors of the normalized W-versus-packing linear map on the formal parity lattice are exactly
```
1, 4, 16, 64, ... , 2^(2 floor((n-1)/2)).
```
All odd primes are units. If the empty pack is fixed and nonempty coefficients are parameterized by a_d/2 (integers because every nonempty pack has a cycle), the variable-coordinate Smith factors are 2^(d+1), d=2,4,...,2 floor((n-1)/2). This is a theorem about the universal integral linear map, not a claim that all formal vectors are realized by tournaments.

### Modular visibility

Knowing every normalized w_m modulo 2^K recovers exactly the variable packing coefficients a_d/2 modulo 2^max(0,K-d-1), and no additional precision on the formal lattice. Hence modulo eight the entire normalized W register is universal; modulo 16 it detects the parity of the directed triangle count; modulo 64 it reads triangle count mod8 and pentagon parity (the disjoint triangle pairs carry an extra factor two). More generally any pack with total covered vertices >=K contributes zero to w_m modulo 2^K, since its contribution is 2^d 2^(number of cycles) B(b,m). This sharp arithmetic filtration is distinct from reading rational W coefficients without their integral normalizations.

The arctanh inverse also gives nonnegative integer constraints on the signed readouts: every inverse coordinate must be nonnegative and divisible by its indicated power of two. Equality of entire W is exactly equality of the *deficit* packing polynomial, not its named support distribution or isomorphism type.

## Exact independent replay

Compute W with signs ±1 and unscaled r (i.e. multiply each individual S+r factor by 2 and reparameterize r, so its coefficient of r^(m-1) equals 2^(n-m)[r^(m-1)]W). Separately count each odd directed cycle by rooting at its smallest site; a subset recursion chooses a singleton or an odd cycle containing the lowest site. The replay uses exact BigInt throughout and verifies all parity coefficients on 192 independently generated labeled boards, orders 1 through 8.

```js
const N=12,fac=[1n];for(let j=1;j<=N;j++)fac[j]=fac[j-1]*BigInt(j);
let D=Array.from({length:N+1},()=>Array(N+2).fill(0n));D[0][0]=1n;
for(let b=0;b<N;b++)for(let m=1;m<=N;m++)D[b+1][m]=BigInt(m)*(D[b][m-1]-D[b][m+1]);
const B=(b,m)=>{if(D[b][m]%fac[m])throw Error("nonintegral");return D[b][m]/fac[m]};
function check(n,A){
 let M=1<<n,full=M-1,T=Array.from({length:M},()=>Array(n).fill(null));
 for(let i=0;i<n;i++)T[1<<i][i]=[1n];
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(T[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)){
 let t=s|1<<j,p=T[t][j]??=Array(n).fill(0n),q=T[s][i],sg=(A[i]>>j&1)?1n:-1n;
 for(let k=0;k<q.length;k++)if(q[k]!==0n){p[k]+=sg*q[k];p[k+1]+=q[k]}
 }
 let W=Array(n).fill(0n);for(let p of T[full])for(let k=0;k<p.length;k++)W[k]+=p[k];
 let C=Array(M).fill(0n),pc=s=>s.toString(2).replace(/0/g,"").length;
 for(let s=1;s<M;s++)if(pc(s)>=3&&pc(s)%2){
 let i=0;while(!(s>>i&1))i++;function rec(v,rem){if(!rem){if(A[v]>>i&1)C[s]++;return}for(let j=0;j<n;j++)if((rem>>j&1)&&(A[v]>>j&1))rec(j,rem^(1<<j))}
 rec(i,s^(1<<i));
 }
 let P=Array.from({length:M},()=>Array(n+1).fill(0n));P[0][0]=1n;
 for(let s=1;s<M;s++){let v=s&-s;for(let d=0;d<=n;d++)P[s][d]+=P[s^v][d];
 for(let t=s;t;t=(t-1)&s)if((t&v)&&C[t]){let z=pc(t)-1;for(let d=0;d+z<=n;d++)P[s][d+z]+=2n*C[t]*P[s^t][d]}
 }
 for(let m=n;m>=1;m-=2){let q=0n;for(let b=m;b<=n;b+=2)q+=(1n<<BigInt(n-b))*P[full][n-b]*B(b,m);if(W[m-1]!==q*fac[m])throw Error("mismatch n="+n+" m="+m);}
 return P[full];
}
let seed=17;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31}
let num=0;for(let n=1;n<=8;n++)for(let t=0;t<24;t++){let A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(rand())A[i]|=1<<j;else A[j]|=1<<i}check(n,A);num++}
console.log(num);

```

## Structural transfer

[Marked Fibonacci Smith quotient](https://github.com/eliottcassidy2000/each-problem/commit/98a78038d5b8e806a07fa134d7e73b295e64e0ed) separates rank from arithmetic depth; here an entire triangular hierarchy is visible over every odd prime but has the stated dyadic Smith losses. [Selective one-wedge delayed height](https://github.com/eliottcassidy2000/math/commit/041fc0f786755b7cde51860c5def8a2aa13884da) isolates one physical bit at a precise valuation; the tanh chart is a formal global coefficient encoding and does not ensure a physical selector. [Adaptive rank tariff](https://github.com/eliottcassidy2000/each-problem/commit/a8a0907aff4443515afada725ae3a93cf3f4542b) similarly charges actual finite image size, not total number of rows. For the normalized variable packing lattice modulo 2^K the image size is 2^sum_{d>0 even} max(0,K-d-1); this is the exact algebraic read tariff, not a probabilistic Collatz theorem.
