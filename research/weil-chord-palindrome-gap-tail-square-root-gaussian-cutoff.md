# The finite chord-gap tail has a square-root Gaussian cutoff

For a uniform adjacent pair of balanced half-words of length 2m beginning with 1, let Y_m be its positive Hamilton-score gap divided by 2^(2m). The [fixed-threshold limiting law](https://github.com/eliottcassidy2000/math/blob/2ac6ab099e7cd43b8d25805d81ce10b17eaafab7/research/weil-chord-palindrome-adjacent-gap-limit-and-dyadic-heavy-tail.md) has a dyadic heavy tail. The finite codebook retains that phase, with a Gaussian suppression on the square-root log scale:

If k→∞ and k/√m→t with 0≤t<∞, then, for 1≤y≤2,
```
2^k P(Y_m > 2^k y) → exp(−t²/4)·(1−y/3).
```
The convergence is uniform in y over this interval. This concerns the distribution of adjacent gaps, not the maximum short conflict component or a deletion optimum.

## Exact pivot conditioning

Use the [affine carry formula](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md) with a=A+1 ones and B zeros after the pivot zero. A type (A,B) fixes A+1 ones and B+1 zeros in the tail of s=A+B+2 positions. Other than the leading 1, the word is uniform with m−1 ones and m zeros. Therefore its exact type probability before discarding the final address is
```
(m−1)_(A+1) (m)_(B+1) / (2m−1)_(A+B+2),
```
where (x)_d is falling factorial. The missing final address only multiplies probabilities of legal types by 1+O(1/N), with N=binom(2m−1,m−1).

For A=k+j and B=b fixed, divide the type probability by 2^(−s). The numerator's long falling factorial contributes −A²/(2m)+o(1) to the log of the ratio after extracting powers of m; the denominator contributes −A²/(4m)+o(1). The terms from fixed b are o(1). Consequently the ratio tends to exp(−t²/4). The same expansion holds when B=k+j and A is fixed. The finitely many initial prefix digits after the leading one still tend, conditional on either type, to independent fair bits: deleting O(√m) tail positions changes the remaining one proportion by o(1).

The gap at that type is Kz+C+2d, with z the stripped-prefix integer. For a uniform bound on the offset, take the dummy prefix 10 in the elementary-carry telescope. For a carry with r trailing ones, its low coordinate is below 2^(a+B+1); thus the constant in that summand is at most its positive z-slope plus 4. Each slope is at least 6, so 0≤C≤5K/3, and the extra 2d/K is at most 1/3. Writing S(A,B)=K/2^(a+B+2), the normalized gap is therefore at most 3S(A,B)≤9·2^max(A,B). Conditional on A=k+j and a fixed B, the normalized gap divided by 2^k converges to 2^j U with U uniform on [0,1]. The symmetric limit is identical.

## Justifying the rescaled tail sum

A term in the tail requires max(A,B)≥k−4. When s≤m, the conditional probability of any prescribed s-bit suffix is at most a constant times 2^(−s): write the ratio to the fair-bit probability as the binomial point mass for the remaining count divided by the central point mass for the full count. The numerator is O((2m−s)^(-1/2)) and the denominator is of order m^(-1/2). When s>m the same argument bounds the ratio by O(√m), so the total of those types, even multiplied by 2^k, tends to zero. For s≤m the event both A and B ≥ k−4 has negligible probability O(2^(−2k)). Thus separate the two possible long runs and sum using the uniform geometric bound. For fixed y the limit is
```
exp(−t²/4) Σ_(j≥1) 2^(−j)(1−y·2^(−j))
 = exp(−t²/4)(1−y/3).
```
Uniformity in y follows from monotonicity of the finite tail and continuity of this limit on a compact interval.

This also explains the finite mean from the previous telescoping proof. Each dyadic band at k/√m≈t contributes asymptotically exp(−t²/4)/2 to the mean, because the integral of 1−y/3 over y in [1,2] is exactly 1/2. The contribution integrated over compact positive ranges of t is a Riemann sum (the sequence-wise limit above is uniform on such ranges). Exhausting those ranges gives sqrt(πm)/2, agreeing with the independently known total mean, so no unaccounted log scale contributes a positive fraction of it.

The [period-versus-residue card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) motivates retaining mantissa y; the [shared-witness card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates conditioning the prefix on that same suffix rather than multiplying finite marginals; [exact-versus-noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes the fixed-threshold limit from an approximation uniform at growing thresholds.

## Finite check

The exact integer rank oracle checks both phases without enumerating addresses. For example, m=144 and k=12 gives 0.4950890854 at y=1 and 0.3643031427 at y=3/2, approaching 0.5192005220 and 0.3894003915 for t=1. These finite values are evidence about the speed of convergence, not part of the limiting proof.

```js
function sampled(m,k,num,den){
 const tab=Array.from({length:2*m+1},(_,n)=>Array(n+1).fill(1n));
 for(let n=2;n<=2*m;n++)for(let j=1;j<n;j++)tab[n][j]=tab[n-1][j-1]+tab[n-1][j];
 const C=(n,j)=>j<0||j>n?0n:tab[n][j];
 function rank(n,j,x){
   if(x<0n)return 0n;
   if(x>=(1n<<BigInt(n))-1n)return C(n,j);
   let a=0n;for(let i=n-1;i>=0;i--)if((x>>BigInt(i))&1n){a+=C(i,j);j--;}
   return a+BigInt(j===0);
 }
 function H(s){let a=0n,r=0n,b=0n;for(const x of s+[...s].reverse().join("")){const p=BigInt(x);if(!p)r+=a+b;a=2n*a+p;b=p;}return r;}
 const D=BigInt(num)*(1n<<BigInt(2*m+k))/BigInt(den);
 let over=0n,all=0n;
 for(let a=1;a<=m;a++)for(let b=0;b<=m;b++){
   const L=2*m-a-b-1,w=m-a-1;
   if(L<1||w<0||w>L-1)continue;
   const l="0"+"1".repeat(a)+"0".repeat(b),r="1"+"0".repeat(b+1)+"1".repeat(a-1);
   const K=6n+(1n<<BigInt(a+2))*((1n<<BigInt(2*b))-1n)+(1n<<BigInt(b+3))*((1n<<BigInt(2*(a-1)))-1n);
   const c=H("10"+l)-H("10"+r),n=C(L-1,w);
   all+=n;
   if(L===1){if(c+2n>D)over+=n;continue;}
   let z=(D-c)/K;
   if(D<c){over+=n;continue;}
   if(K*z+c+2n*(z&1n)>D)z--;
   over+=n-rank(L-1,w,z);
 }
 if(all!==C(2*m-1,m-1)-1n)throw Error("partition");
 return {over,all,scaled:2**k*Number(over)/Number(all)};
}
for(const m of [16,36,64,100,144])for(const [a,b] of [[1,1],[3,2]])
 console.log(m,a/b,sampled(m,Math.sqrt(m),a,b).scaled);
```
