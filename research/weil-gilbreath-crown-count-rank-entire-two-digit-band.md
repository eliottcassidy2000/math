# All two-digit crown count ranks, and the digit-borrow tensor

Let p be prime with p|m, m≥3. On K sites, the row for a fixed prefix inventory counts realizations of each suffix inventory with at most t same-color matches. Assume p≤t<min(2p,K). Write t=p+s, r=(K−1) mod p, d=floor((K−1)/p) mod p, g=r+1.

## Four exact cases

In shear degree n=0,…,K, divide the y-exponent into blocks with a fixed high part above its lowest two digits, indexed by l=0,p²,2p²,…≤n. Put N=min(n−l,p²−1), Q=floor(N/p), A=N mod p, and (x)_+=max(0,x). The following gives the rank of each block over F_p:

| Regime | Equivalent multiplication | Block rank |
|---|---|---|
| r≥s, d≠0 | 1 | N+1 |
| r≥s, d=0 | Y+f(X), ord f=g (f=0 if g=p) | N+1−min(p,g(Q+1),gQ+A+1) |
| r<s, d≠1 | X^g | Q(p−g)+(A−g+1)_+ |
| r<s, d=1 | X^g Y | (Q−1)_+(p−g)+1[Q≥1](A−g+1)_+ |

Sum over l and n, multiplying each degree sum by binomial(K−n+m−3,m−3). In particular **rank is constant over the whole first interval 0≤s≤r, and constant over the whole remainder r<s<p**. Any change occurs at the single threshold s=r+1. For example, at m=p=3, K=7 the ranks at t=3,4,5 are 36,21,21; at K=8 they are 45,45,12; at K=11 they are 41,41,22. At K=7 the new allowance loses fifteen directions despite moving to a less restrictive counting condition.

## Proof

The [Hasse threshold reduction](https://github.com/eliottcassidy2000/math/blob/7ea0033670ed22c1556ab5a70e6709d3bb3d03d0/research/erdos-gilbreath-crown-near-count-hasse-pascal-rank.md) gives the operator Σ_j binomial(K−j−1,t−j) H_j up to invertibles. Using the digit-factorial basis of [the first mixed allowance](https://github.com/eliottcassidy2000/math/blob/c4b081b8785e56a7d91a97d495cc298b4d3186a1/research/weil-gilbreath-crown-count-rank-first-two-digit-allowance.md), its transpose is multiplication by F(X)+YG(X) on the finite Ferrers algebra with monomial basis X^aY^q for 0≤a,q<p and a+pq≤N. In the coefficient at j=b+ph, h=0,1, insert the unit factor 1/b!, which does not affect any valuation.

For j=p+b, 0≤b≤s, Lucas tests just whether (r−b) mod p is at least s−b. Thus G has order 0 if r≥s, otherwise g. For j=b≤s with b≤r, the low-digit test passes exactly when r≥s, and the high-digit factor is d. For b≤s with b>r, it always passes and the high-digit factor is d−1. Finally for s<b<p, the low-digit target is p+s−b, and the test passes iff r≥s and b>r. The high-digit target is zero. This exhausts F.

When r≥s and d≠0 the constant term is a unit. When r≥s and d=0, divide by G to obtain Y+f(X) as in the earlier t=p proof: substituting Y=−f(X), the two first forbidden Ferrers monomials have X-orders g(Q+1) and gQ+A+1, and X^p also vanishes. When r<s and d≠1, factor X^g, leaving a unit (the leading coefficient of F is nonzero). When r<s and d=1, F vanishes identically and G/X^g is a unit. In the last two cases count destination monomials with a≥g and, for the Y case, q≥1. None of the removed low-digit rows can be replaced by arithmetic carry: they are absent in the digitwise algebra.

## Exact transfer for arbitrary t<K

The same construction gives a two-state transfer representation of the transposed multiplier for *any* t, without asserting a rank formula past two digits. Put C=K−1−t. Write C_i,t_i,j_i for base-p digits. When subtracting j from t, the incoming borrow β and outgoing borrow γ are in {0,1}, and u_i=t_i−j_i−β+pγ must lie in [0,p−1]. The transition weight (a polynomial in the digit variable X_i) is
```
choose(C_i+u_i,u_i) X_i^j_i / j_i!   if C_i+u_i<p,
0                                  otherwise.
```
Sum over j_i=0,…,p−1 in each transition. Multiply these two-by-two transition matrices from the least significant digit up, taking the entry from borrow 0 to borrow 0. This gives precisely all coefficients: the factor binomial(C+(t−j),t−j) is nonzero iff adding C and t−j has no carry, by Lucas (or its valuation version). The digits and their Ferrers cutoff are kept, so one still has the exact operator, not just the coefficient histogram. This is a parallel to named Rule 90 Pascal addresses: digitwise convolution is exact, but the borrow is additional state rather than visible in a bare support count.

The result concerns counts, not the component-support capacity in [the four-palette theorem](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md), nor prime adjacency. The [integral bidiagonal model](https://github.com/eliottcassidy2000/math/blob/d1ba5388d733837b13e1559cdc02cd1f677a9f1c/research/hadamard-gilbreath-one-match-crown-primary-bidiagonal.md) is a different fingerprint retaining p-adic valuation. Here only the modular rank is asserted.

## Replay

The first replay constructs the Lucas-Hasse matrix entry by entry and eliminates it, independently of the four-case derivation, for 22,398 sampled blocks-of-degree cases at p=2,3,5,7,11. The second replay compares with the original combinatorial m=3 count, using `dim3` from the cited Hasse note.

```js
function choose(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a}
function layer(N,p,r,d,s){
 const Q=Math.floor(N/p), A=N%p, g=r+1;
 if(r>=s)return d?N+1:N+1-Math.min(p,g*(Q+1),g*Q+A+1);
 if(d!==1)return Q*(p-g)+Math.max(0,A-g+1);
 return Math.max(0,Q-1)*(p-g)+(Q?Math.max(0,A-g+1):0);
}
function dimension(K,m,p,t){
 const r=(K-1)%p,d=Math.floor((K-1)/p)%p,s=t-p;
 let sum=0;
 for(let n=0;n<=K;n++){
   let z=0;for(let l=0;l<=n;l+=p*p)z+=layer(Math.min(n-l,p*p-1),p,r,d,s);
   sum+=z*choose(K-n+m-3,m-3);
 }
 return sum;
}
function lucas(a,b,p){
 if(a<0||b<0)throw Error();
 let out=1;
 while(b){const A=a%p,B=b%p;if(B>A)return 0;out=(out*choose(A,B))%p;a=Math.floor(a/p);b=Math.floor(b/p);}return out;
}
function independent(n,K,p,t){ 
 let out=0;
 for(let l=0;l<=n;l+=p*p){
 const N=Math.min(n-l,p*p-1), M=Array.from({length:N+1},(_,a)=>Array.from({length:N+1},(_,b)=>b<a||b-a>t?0:lucas(K-b+a-1,t-b+a,p)*lucas(b,b-a,p)%p));
 let rank=0;
 for(let c=0;c<=N;c++){
 let k=rank;while(k<=N&&!M[k][c])k++; if(k>N)continue;
 [M[k],M[rank]]=[M[rank],M[k]];let u=1;while(u*M[rank][c]%p!==1)u++;
 for(let i=rank+1;i<=N;i++)if(M[i][c]){const z=M[i][c]*u%p;for(let j=c;j<=N;j++)M[i][j]=(M[i][j]-z*M[rank][j]%p+p)%p;}
 rank++;
 }out+=rank;
 }
 return out;
}
let count=0;
for(const p of [2,3,5,7,11])for(let K=p+1;K<=2*p*p+2;K++)for(let t=p;t<Math.min(K,2*p);t++){
 const samples=[...new Set([0,Math.min(K,p-1),Math.min(K,p),Math.min(K,p*p-1),K-2,K-1,K])];
 for(const n of samples){let z=0;for(let l=0;l<=n;l+=p*p)z+=layer(Math.min(n-l,p*p-1),p,(K-1)%p,Math.floor((K-1)/p)%p,t-p);if(z!==independent(n,K,p,t))throw Error([p,K,t,n,z]);count++;}
}
const table=Array.from({length:11},(_,i)=>[i+4,...[3,4,5].map(t=>i+4>t?dimension(i+4,3,3,t):1)]);
if(count!==22398)throw Error(count);
for(let K=4;K<=14;K++)for(let t=3;t<Math.min(6,K);t++)
 if(dim3(K,3,t)!==dimension(K,3,3,t))throw Error([K,t]);
```
