# Grouped wheel phases recover higher coincidence classes integrally

Extend the [pair-energy divisor inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/19b3891a4c1dda5128ec3469dcb0910c3a76acfe/cards/marked-ray-escape/gilbreath-wheel-pair-energy-divisor-inverse.md). The [single-seed inverse](https://github.com/eliottcassidy2000/math/blob/4baac3201daf503379f2c139decd0102188f0995/research/gilbreath_wheel_provenance_inversion_integral_cokernel_20261214.md) has a denominator, while the equality type of marked tuples can be read over the integers. Distinguish this from [losing joint address through proper projections](https://github.com/eliottcassidy2000/math/blob/89b5d35f642b476b581d8aac6b874aeba451bcbb/research/gilbreath_all_proper_driver_marginals_apex_parity_trade_20261214.md).

For k named marks at prime p, let rho be their residue equality partition. Weight each tuple by any integer. For probe partition pi give each nonsingleton block B its own common forbidden phase; use independent phases between blocks and ignore singleton blocks. Sum the retained tuple weights over all phase choices. The response is

    R_pi(rho) = product over nonsingleton blocks B in pi of (p - number of rho-blocks meeting B).

Write delta_S(rho) for the indicator that the marks of S agree. Inclusion-exclusion on the distinct residues gives

    p - number of rho-blocks meeting B
      = p - |B| + sum over S⊆B, |S|≥2 of (-1)^|S| delta_S(rho).

A product of chosen indicators from different blocks is 1[tau refines rho], where tau keeps the chosen subsets together and splits all other marks. Every such tau refines pi. The top term tau=pi occurs exactly once with coefficient ±1. So the raw-probe matrix is a product of an integer triangular matrix with unit diagonal up to sign and the partition incidence matrix, also unit triangular. The raw matrix has determinant ±1. Impossible partitions at a small prime just have zero weight. On a squarefree wheel, tensor the local matrices using CRT. If p≥k at each prime, all partitions are realized and the product of the Bell numbers is the exact minimum number of linear scalar queries for arbitrary weighted class totals.

## One phase first fails on four marks

Giving just one shared phase to any subset and reading the total spans precisely the constant and the single-block indicators. For p≥k those are independent in the partition incidence basis, giving rank 2^k-k. At four marks that is 12 instead of 15. A concrete trade is

    plus:  {12|34, 1|2|3|4}
    minus: {12|3|4, 1|2|34}.

These two banks have equal raw single-phase totals on every subset, but the grouped probe 12|34 differs by exactly one. The three ways to pair the four sites are exactly the missing incidence directions. You do not get them by adding the two named pair reports separately.

This is a finite programmable phase or admissibility statement, not recovery of each actual residue, not a consecutive-prime occurrence theorem, and not an absolute shtuka. The replay checks exact determinants through 52 partitions and the four-mark trade.

```js
function P(n){let out=[];function V(a,m){if(a.length===n){out.push(a.slice());return}for(let x=0;x<=m+1;x++)V([...a,x],Math.max(x,m))} V([], -1);return out}
function blocks(pi){const B=[];for(const [j,i] of pi.entries())(B[i]??=[]).push(j);return B.filter(b=>b.length>=2)}
function raw(pi,rho,p){return blocks(pi).reduce((q,b)=>q*BigInt(p-new Set(b.map(i=>rho[i])).size),1n)}
function det(a){let d=1n;for(let k=0;k<a.length-1;k++){let K=k;while(K<a.length&&a[K][k]===0n)K++;if(K===a.length)return 0n;if(K!==k){[a[k],a[K]]=[a[K],a[k]];a.sign=-(a.sign??1n)}const v=a[k][k];for(let i=k+1;i<a.length;i++){for(let j=k+1;j<a.length;j++){const x=v*a[i][j]-a[i][k]*a[k][j];if(x%d)throw Error('not exact');a[i][j]=x/d}a[i][k]=0n}d=v}return (a.sign??1n)*a.at(-1).at(-1)}
for(let n=1;n<=5;n++)for(const p of [2,3,5,7]){
 const ps=P(n),a=ps.map(pi=>ps.map(rho=>raw(pi,rho,p)));const d=det(a);if(d*d!==1n)throw Error('not unimodular');
}
const plus=[[0,0,1,1],[0,1,2,3]],minus=[[0,0,1,2],[0,1,2,2]];
for(let s=0;s<16;s++){const v=A=>A.reduce((q,r)=>q+7-new Set(r.filter((_,j)=>s>>j&1)).size,0);if(v(plus)!==v(minus))throw Error('single-phase collision');}
if(plus.reduce((n,r)=>n+raw([0,0,1,1],r,7),0n)-minus.reduce((n,r)=>n+raw([0,0,1,1],r,7),0n)!==1n)throw Error('pair-pair');
console.log('20 exact determinants through 52 partitions and the four-mark obstruction');
```
