# The odd-prime Pascal fold: local Vandermonde ranks plus one smaller register

The [binary ragged-gap calculation](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) has an exact prime-characteristic analogue. The [binary graph representation](https://github.com/eliottcassidy2000/math/blob/0819ade895fb4498295c39140e8cf6327b3b0282/research/gilbreath-ragged-gap-pascal-series-parallel-graphic-decoder.md) does **not** extend as a graph: characteristic five already produces the uniform rank-two matroid on five sites. This distinguishes a Frobenius-compatible recursion from a binary-only geometric interpretation.

## Local fibers and the single tail call

Over F_p, let L=p^k and let R_s(E) be the rank of the columns (1+x)^j mod x^s with marked address set E⊆{0,…,L−1}. Outside that period use residues modulo L and keep any aliases as identical columns if counting completions. Set H=L/p and s=aH+b, 0≤b<H (s=L is allowed with a=p,b=0). Let m_i count selected addresses congruent to i modulo H. Then
```
R_s(E) = sum_i min(a,m_i) + R_b({i : m_i>a}).
```
The tail call uses period H, with R_0=0 and the one-site base case. To prove it, write j=i+tH. Frobenius gives (1+x)^j=(1+x)^i(1+x^H)^t. In each complete block of H rows the Pascal factors (1+x)^i form a basis. The a full blocks therefore reduce independently by address i to the first a binomial moment rows in t. Those rows are evaluations of polynomials of consecutive degrees 0,…,a−1 with invertible leading coefficients since a≤p. On m_i distinct t they have rank min(a,m_i). On their kernel the next moment, if needed, is onto F_p exactly when m_i>a, by the same Vandermonde argument. The last partial block applies the smaller Pascal map to these one-dimensional residual moments. This proves both the rank and the exact number p^(|E|−rank) of completions of any consistent read.

For p=2 this is the series–parallel fold. At p=5,L=5,s=2 the columns are (1,t) for five distinct t. All pairs are independent and all triples dependent. A simple graph of graphic rank two can have at most three edges, so there is no graph giving these circuits. This is a literal obstruction to exporting the binary cycle proof unchanged.

## What the window statement does and does not transfer

For a *linear* Pascal evolution (1+z)^D, choose D=L−s and read coefficients g through g+w−1 of V(z)(1+z)^D where g=D−w and the unknown gap V has degree <g. Assume w≥s and w≤D. Below degree L the multiplier equals (1+z)^(-s). Polynomial division by (1+z)^s removes only a polynomial supported below g, and leaves a remainder of degree <s. A vanishing read begins with s consecutive zero coefficients, forcing all later coefficients of the quotient's tail to vanish by its order-s recurrence. That rational tail can be a polynomial only for zero remainder. Hence the above rank measures the actual conditional output rank in the linear model. For the signed-difference convention, a checkerboard sign change conjugates addition and subtraction, preserving ranks. In the **integer absolute-difference** Gilbreath array only the binary reduction identifies signed and unsigned differences automatically; this odd-prime test cannot be applied to the prime array without retaining its sign data. The [marked odd-prime reconstruction themes](https://github.com/eliottcassidy2000/abstract-structures/blob/47ba3fd432257bae29218af65c215d858dd03eb1/concepts/exact-vs-noisy-traces/named-cycle-kernel-versus-erasure-of-one-read.md) likewise caution against carrying over a binary read unchanged.

## Replay

38,816 checks compare the recursion to direct matrix elimination in characteristics 2,3,5,7.
```js
function fold(p,L,s,E){
 if(!s||!E.length)return 0;
 if(L===1)return 1;
 let H=L/p,a=Math.floor(s/H),b=s%H,M=Array(H).fill(0);
 for(const j of E)M[j%H]++;
 let v=M.reduce((u,m)=>u+Math.min(a,m),0);
 return v+fold(p,H,b,M.flatMap((m,j)=>m>a?[j]:[]));
}
function pas(p,L){
 let A=Array.from({length:L},()=>Array(L).fill(0));
 for(let j=0;j<L;j++){A[j][0]=1;for(let i=1;i<=j;i++)A[j][i]=(A[j-1][i-1]+A[j-1][i])%p;}
 return A;
}
function rk(p,C){
 let R=0,N=C[0]?.length??0;
 for(let i=0;i<N;i++){
  let j=C.findIndex((r,k)=>k>=R&&r[i]);if(j<0)continue;
  [C[j],C[R]]=[C[R],C[j]];
  for(let u=R+1;u<C.length;u++)if(C[u][i]){
   let a=C[R][i],b=C[u][i];for(let k=i;k<N;k++)C[u][k]=(a*C[u][k]-b*C[R][k]+p*p)%p;
  } R++;
 }
 return R;
}
function replay(){
 let seed=651,K=0;
 for(const [p,L] of [[2,8],[3,9],[5,5],[3,27],[5,25],[7,49]]){
  const A=pas(p,L);
  for(let s=0;s<=L;s++)for(let m=0;m<(L<=9?2**L:300);m++){
   const E=Array.from({length:L},(_,j)=>j).filter(j=>{
    if(L<=9)return (m>>j)&1;
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%17<7;
   });
   if(fold(p,L,s,E)!==rk(p,E.map(j=>A[j].slice(0,s))))throw Error([p,L,s,E]);K++;
  }
 }
 return K;
}
console.log(replay());
```
