# Odd-length converse trace: the growing-order supercritical crossover

Extends [Gauss's growing-order result](https://github.com/eliottcassidy2000/math/commit/a93ded8091d36227478cee00bf3e70a73e7091eb). Let M=binom(n,2), z=exp(−2L/M), and s_n=(n/2)z−log n+1. Let Δ_n(L) be the ordinary physical arc-flip trace minus its converse-twisted trace. If L is **odd** and s_n→s>0, then
`
(1/n) log(Δ_n(L)/M^L) → s.
`
In particular the same supercritical exponent appears on both length parities. The subcritical fixed-margin expansion is Gauss's. The narrower odd critical window s_n→0 is not decided here. More quantitatively, below the known logarithmic upper bound the proof supplies a lower bound exp(n s_n−O(log³ n)) for the positive term and an upper bound exp(O(log² n)) for the term it must beat, whenever s_n stays bounded.

## Recombine the positive and negative ends before estimating

In the signed Burnside support formula write
`
P_pi(X)=prod over edge orbits O of (1+epsilon_O X^|O|).
`
The polynomial average gives the multiplicities t_k of the support-degree eigenvalues M−2k. Complementing the support reverses P_pi and multiplies it by sign(pi): the product of the orbit signs is the orientation sign of the full support, which is sign(pi). Put f(x)=(1−2x/M)_+^L and let E act by unit shift. Define
`
A_pi=P_pi(E)f(0),      B_pi=P_pi(−E)f(0).
`
The trace gap is twice the contribution of odd support degrees. Reindex the negative eigenvalues by complement, remembering the extra minus sign for odd L. Then
`
Δ_n(L)/(2M^L) = (sum over odd pi of A_pi − sum over pi in C of B_pi)/n!,
`
where C is the odd permutations if M is even and the even permutations if M is odd. This exact decomposition lets transpositions supply the main term; no assumption about cancellation of random asymmetric supports is needed.

## Finite differences control the signed terms

In this regime L>M for large n. The truncated power f has alternating derivative signs through order M on x≥0, interpreted by the integral form of finite differences at the cutoff. A product of at most M negative-shift factors (1−E^h) is an iterated integral of the corresponding nonnegative signed derivative. Positive-shift factors (1+E^h) preserve positivity too. Hence A_pi and B_pi are nonnegative. Dropping a negative-shift factor can only increase the value because the remainder is still a nonnegative function.

In P_pi(−E), a singleton edge orbit becomes a positive-shift factor only if pi swaps its two endpoints. There are at most n/2 such orbits. Every other positive-shift factor has length at least two. Drop all negative factors, and use f(k)≤z^k. Uniformly in pi this bounds B_pi by (1+z)^(n/2)(1+z²)^(M/2)=exp(O(log² n)). This is subexponential even after averaging, for either choice of C.

For a transposition,
`
P_pi(E)=(1−E)(1+E)^binom(n−2,2)(1+E²)^(n−2).
`
Keep only the zero shift in the last positive factor. Since f(k+1)≤z f(k), the result is bounded below by (1−z) Σ_k binom(b,k) f(k), where b=binom(n−2,2). Under the binomial tilt with odds z, k=O(n log n) with probability bounded away from zero, and in that range f(k)≥z^k exp(−O(log³ n)). Thus one transposition, and a fortiori the transposition sum, gives at least exp(−O(log³ n))(1+z)^b/n!. Its logarithm is ns_n−O(log³ n) by Stirling, using b=M−O(n). For s>0 this dominates all the B_pi contributions. Gauss's absolute-value upper bound completes the limit.

The finite replay below verifies the exact signed recombination and nonnegativity on 1,354 permutation partitions. The asymptotic lower bound is analytic, not extrapolated from the replay.
```js
function* partitions(n,m=1,a=[]){if(n===0){yield a;return;}for(let k=m;k<=n;k++)yield*partitions(n-k,k,[...a,k]);}
const fac=n=>{let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function audit(){
 let checks=0;
 for(let n=4;n<=15;n++)for(const L of [n*(n-1)+1,n*(n-1)+5]){
  const M=n*(n-1)/2, den=fac(n);let pos=0n,neg=0n,raw=0n;
  const f=Array.from({length:M+1},(_,k)=>BigInt(Math.max(0,M-2*k))**BigInt(L));
  for(const sizes of partitions(n)){
   let a=Array(M+1).fill(0n);a[0]=1n;let d=0,cen=1n;
   const mult=new Map();
   sizes.forEach(x=>{cen*=BigInt(x);mult.set(x,(mult.get(x)??0)+1);});
   for(const v of mult.values())cen*=fac(v);
   function push(l,s){for(let j=d;j>=0;j--)a[j+l]+=s*a[j];d+=l;}
   for(let i=0;i<sizes.length;i++){
    const v=sizes[i];for(let t=0;t<Math.floor((v-1)/2);t++)push(v,1n);
    if(v%2===0)push(v/2,-1n);
    for(let j=0;j<i;j++){const w=sizes[j],g=gcd(v,w);for(let t=0;t<g;t++)push(v*w/g,1n);}
   }
   const sg=(n-sizes.length)%2!==0;
   let A=0n,B=0n,C=0n;
   for(let j=0;j<=M;j++){
    A+=a[j]*f[j];B+=(j%2?-1n:1n)*a[j]*f[j];
    if(j%2)C+=a[j]*BigInt(M-2*j)**BigInt(L);
   }
   if(A<0n||B<0n)throw Error("positivity");
   const w=den/cen;
   if(sg)pos+=w*A;
   if(sg===(M%2===0))neg+=w*B;
   raw+=w*C;checks++;
  }
  if(raw!==pos-neg)throw Error("converse normalization");
 }
 return checks;
}
console.log(audit());
```
