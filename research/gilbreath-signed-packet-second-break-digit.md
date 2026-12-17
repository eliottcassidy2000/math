# The second signed packet break also sees the packet count modulo 4

This extends the [first precision-break law](https://github.com/eliottcassidy2000/math/blob/b952dbcb8835139a74db542468519e417ecc765a/research/gilbreath-signed-plateau-packets-extra-digit-and-first-break.md) to arbitrary packet count and one further digit. It concerns signed linear differences in a collar only, not the absolute-difference prime wall.

Take r≥1 factors X^(ell_i)−1 with every v_p(ell_i)=a≥1. Put N=p^a, k=v_p(r), and divide the product by X−1 to make the plateau output. The deepest compact signed lift modulo p^(k+3) is exactly rN−1 minus the following loss:

| Condition | Loss |
|---|---:|
| p=2, k≥2 | 2N |
| p=2, k=1 or r≡3 mod 4 | N |
| p=2, r≡1 mod 4 | N−p^max(a−2,0) |
| p=3, k≥1 | 2N |
| odd p in the remaining cases, r≢1 mod p | 2(N−N/p) |
| odd p in the remaining cases, r≡1 mod p | N−p^max(a−2,0) |

In particular two odd packet counts can have the same p-adic valuation yet break differently at the very next higher digit: at p=2, r=3 loses N while r=5 loses N−p^max(a−2,0), relative to their respective binary depths. In a power-of-two packet the loss doubles from N to 2N at this precision if k≥2.

## Proof

In the local coordinate Y=X−1 each input factor is (X^N−1) times a unit at Y=0. Multiplying by a unit leaves the first nonvanishing degree unchanged. Write X^N−1=Y^N+pH. The expansion of its r-th power has terms binom(r,j)p^j H^j Y^(N(r−j)). Because j binom(r,j)=r binom(r−1,j−1), the scalar valuation is at least k+j−v_p(j). Only j=1,2 and the exceptions j=3 at p=3 and j=4 at p=2 can contribute below precision k+3.

The j=1 coefficient has scalar valuation k+1, so H is visible modulo p². Its first visible degree is p^max(a−2,0), from v_p(binom(p^a,i))=a−v_p(i) for 1≤i<p^a. The j=2 coefficient is visible exactly when r≢1 mod p at odd p; at p=2 it is visible exactly when r is even or r≡3 mod 4. When k≥2 at p=2, j=4 is visible with scalar valuation k+2; for k≤1 it is invisible since the term contains 2^4. At p=3 the j=3 term is visible exactly for k≥1: then binom(r−1,2) is a unit mod 3. In the j=2 term at p=2 with r even, the scalar valuation is k+1 rather than k+2. This still gives first degree N for the H² factor: modulo 4, cross terms with any even coefficient vanish and squares of even coefficients vanish, so H² has the same first degree as mod 2. In all other visible j≥2 terms the scalar valuation is k+2, and the first degree of H^j is jN/p. Therefore the largest visible j≥2 gives the unique least degree whenever present, since 2(N−N/p)≥N exceeds the loss for j=1. If there is no such j, the j=1 degree is the first. Division by Y subtracts one, proving the table.

The reusable seam data here are the factor valuation and one small packet-count residue, not a record of every overlapping shift. As in the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the right data for a higher digit can differ from those for the preceding one.

```js
const vp=(n,p)=>{let k=0;while(n%p===0){n/=p;k++;}return k;};
const mul=(A,B,M)=>{const C=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%M;return C;};
for(const p of [2,3,5,7])for(let a=1;a<=2;a++)for(let r=1;r<=30;r++){
 const N=p**a,k=vp(r,p),M=BigInt(p)**BigInt(k+3);
 let j=p===2?(k>=2?4:k===1||r%4===3?2:1):p===3&&k>=1?3:r%p===1?1:2;
 const depth=r*N-(j===1?N-p**Math.max(a-2,0):j*(N-N/p))-1;
 let coeff=1n,A=[0n];for(let z=1;z<=N;z++){coeff=coeff*BigInt(N-z+1)/BigInt(z);A.push(coeff%M);}
 let P=[1n];for(let i=0;i<r;i++)P=mul(P,A,M);
 if(P.findIndex(x=>x!==0n)-1!==depth)throw Error([p,a,r,j,depth]);
}
```
