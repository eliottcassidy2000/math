# Full Smith factors of the universal binary Pascal blocks

This closes the individual-block question in [Ramanujan’s universal Toeplitz reduction](ramanujan_binary_seam_full_smith_universal_pascal_blocks_20261211.md), and proves the rectangle extremality observed in [Shannon’s skew-Schur/trie algorithm](https://github.com/eliottcassidy2000/math/commit/38b936cbdd59f36b0f0431f79577b17b28eb5378).

The mth Smith factor of P_K, for 1≤m≤K+1 in increasing order, is exactly

    2^e_m,   e_m = v₂((K+m+1)! / (K−m+1)!).

These are windows of 2m consecutive integers centered between K+1 and K+2. Every factor within a block is distinct because each enlargement adds endpoints of opposite parity. At m=K+1 the formula recovers 2(K+1)−s₂(K+1) for the largest exponent.

## Rank drops determine every determinantal divisor

Reverse columns of P_K and divide every entry by (K+1)(K+2). The result is the leading (K+1)-square of the Hankel polynomial matrix evaluated at x=K:

    H_(a,b)(x) = 2^(a+b+1) (x)_(a+b)/(a+b+2)!,

with falling factorial (x)_e. This includes the zero entries beyond the reversed triangular boundary. Each entry is in Z_(2)[x], since v₂((e+2)!)=e+2−s₂(e+2)≤e+1.

At x=r≥0 all rows a>r vanish. At x=−r−3, the expression is (−2)^(a+b) times binom(a+b+r+2,r)/binom(r+2,r), a degree-r polynomial in a+b, so the rank is also at most r+1. Every size-m minor therefore contains

    D_m(x) = ∏_(r=0)^(m−2) [(x−r)(x+r+3)]^(m−r−1).

At either specialization, constant rational row operations produce at least m−r−1 rows vanishing there, proving the multiplicity. The product is monic, so divisibility over Q[x] is also divisibility in Z_(2)[x].

The leading m-square has degree at most m(m−1), precisely the degree of D_m. Its leading coefficient is

    (−1)^(m(m−1)/2) · 2^(m²) · ∏_(j=1)^(m−1) j! /
                                     ∏_(a=0)^(m−1) (a+m+1)!.

For this determinant, take the leading terms, factor out powers of two, then multiply row a of the reciprocal-factorial matrix by (a+m+1)!. The resulting polynomials in a have degrees m−1,…,0 and leading coefficients one, yielding the signed Vandermonde at 0,…,m−1. The displayed constant is a 2-adic unit: Legendre reduces its valuation to

    −m + ∑_(j=m+1)^(2m) s₂(j) − ∑_(j=1)^(m−1) s₂(j) = 0,

by splitting the popcounts through 2m into even and odd indices. Thus the corner is D_m times a unit and attains the minimum valuation of every size-m minor.

Restoring the scalar prefactor, the minimum valuation is m v₂((K+1)(K+2)) plus
∑_(r=0)^(m−2)(m−r−1)[v₂(K−r)+v₂(K+r+3)]. Taking consecutive differences gives the factorial window. The triangular determinant of P_K is a power of two, so no other prime enters. Insert these explicit factors in Ramanujan’s block sum and sort to get every sufficient-depth binary seam Smith list. This is an integral read quotient result, not a nonnegative move-connectivity or arithmetic shtuka result.

## Independent replay

Exact 2-local pivoting modulo 2^(2K+10) checks all 2,556 factors through K=70.

```js
const v=x=>{if(!x)return 10000;let n=0;while(!(x&1n)){x>>=1n;n++}return n};
const C=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r};
let checked=0;
for(let K=0;K<=70;K++){
 const N=K+1,B=2*N+8,mask=(1n<<BigInt(B))-1n;
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<=j?(1n<<BigInt(N+i-j))*C(K+2,j-i):0n));
 function inverse(x){let z=1n;for(let b=1;b<B;b*=2)z=z*(2n-x*z)&mask;return z}
 let sum=0;
 for(let j=0;j<N;j++){
  let bi=-1,bj=-1,best=10000;
  for(let u=j;u<N;u++)for(let w=j;w<N;w++){let t=v(A[u][w]);if(t<best){best=t;bi=u;bj=w;}}
  [A[bi],A[j]]=[A[j],A[bi]];
  for(let u=0;u<N;u++)[A[u][bj],A[u][j]]=[A[u][j],A[u][bj]];
  const m=j+1;let e=0;for(let r=K-m+2;r<=K+m+1;r++)e+=v(BigInt(r));
  if(best!==e)throw Error([K,j,best,e]);
  const s=BigInt(best), inv=inverse(A[j][j]>>s);
  for(let u=j+1;u<N;u++){const z=((A[u][j]>>s)*inv)&mask;for(let w=j+1;w<N;w++)A[u][w]=(A[u][w]-z*A[j][w])&mask;A[u][j]=0n;}
  sum+=best;checked++;
 }
 if(sum!==N*N)throw Error('det');
}
console.log({blocks:71,checked});

```
