# Exact crown count rank at allowance t=p

Let p divide the number m≥3 of colors. On K>p sites, count inventory realizations with **at most p equal-color matches**. This is the first allowance beyond the single-digit case in [Erdős's Hasse threshold theorem](https://github.com/eliottcassidy2000/math/blob/7ea0033670ed22c1556ab5a70e6709d3bb3d03d0/research/erdos-gilbreath-crown-near-count-hasse-pascal-rank.md). The rank over F_p is exact, including when the operator has no one-factor Hasse derivative decomposition.

Write d=floor((K−1)/p) mod p and e=1+((K−1) mod p).
- If d≠0, the count matrix has full rank.
- If d=0, for each total degree n in the two shear variables and each digit block 0≤j≤floor(n/p²), put N=min(p²−1,n−jp²), Q=floor(N/p), A=N mod p. Its contribution to rank is
```
N+1 − min(p, e(Q+1), eQ+A+1).
```
Sum over the blocks and over n=0,…,K, multiplying the degree-n sum by binomial(K−n+m−3,m−3) for the untouched variables. At a full p² block the contribution is p²−p. For m=p=3 the first exceptional three ranks, at K=10,11,12, are **40,41,46**.

## Proof

The cited Hasse reduction gives ∑_{j=0}^p binomial(K−j−1,p−j) H_j up to invertible factors. Its constant coefficient is d by Lucas, so if d≠0 the positive Hasse terms are nilpotent triangular corrections to a unit. If d=0, the j=p term has coefficient 1. For 1≤j<p, the bottom low digit is p−j, and the top low digit is (K−1−j) mod p. The coefficient is nonzero exactly for j≥e. Thus in divided-power digit coordinates the operator is Y+f(X), where ord_X f=e (and f=0 when e=p).

Here are the precise digit coordinates. In degree n use the exponent b of the shear variable y. Scale its monomial by the inverse product of its base-p digit factorials; then the transpose of H_j is a digitwise shift by the digits of j, with its unit coefficient 1/product(j-digit factorials). This follows directly from Lucas and the diagonal rescaling. Since j≤p, digits above the first two do not move. In the block with high digits fixed, the transposed operator is multiplication by Y+f(X) on the truncated digit algebra
```
F_p[X,Y] / (X^p, Y^p, X^a Y^q for a+pq>N).
```
Its nullity equals the dimension of its cokernel. Quotient by Y+f(X) and substitute Y=−f(X). Every surviving generator becomes a unit times a power of X, of order a+eq. The first omitted monomial at q=Q gives A+1+eQ (irrelevant if A=p−1); the first wholly omitted row q=Q+1 gives e(Q+1) (irrelevant past q=p−1). The reason no later row helps is e>0. Including X^p leaves exactly min(p,e(Q+1),eQ+A+1) basis powers. If f=0, quotient by Y directly; the same formula with e=p counts the remaining powers. This gives the block formula.

The [primary bidiagonal model](https://github.com/eliottcassidy2000/math/blob/d1ba5388d733837b13e1559cdc02cd1f677a9f1c/research/hadamard-gilbreath-one-match-crown-primary-bidiagonal.md) keeps the shear when diagonalization fails; the Hasse threshold theorem retains digit addresses; the [Hall deficit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/012626747be673a37f4c004fc020ff1249c8718f/concepts/marked-path-jet-comparison/gilbreath-crown-weighted-hall-deficit-smith.md) distinguishes count from support. The two-digit quotient here replaces the false assumption that a single Hasse term governs the first mixed allowance. This does not concern actual consecutive primes.

## Replay
Load the exact `dim3` function from Erdős's linked note, then append:

```js
function choose(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;}
function blockRank(n,p,e){
 let out=0;
 for(let l=0;l<=n;l+=p*p){
  const N=Math.min(n-l,p*p-1),Q=Math.floor(N/p),A=N%p;
  out+=N+1-Math.min(p,e*(Q+1),e*Q+A+1);
 }
 return out;
}
function rankAllowanceP(K,m,p){
 const d=Math.floor((K-1)/p)%p,e=1+(K-1)%p;
 if(d)return choose(K+m-1,m-1);
 let r=0;for(let n=0;n<=K;n++)r+=choose(K-n+m-3,m-3)*blockRank(n,p,e);
 return r;
}
for(let K=4;K<=21;K++)if(rankAllowanceP(K,3,3)!==dim3(K,3,3))throw Error(K);
if(JSON.stringify([10,11,12,19,20,21].map(K=>rankAllowanceP(K,3,3)))!=="[40,41,46,133,135,145]")throw Error("audit");
```
