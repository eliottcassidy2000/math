# No eight-site near-crown at external multiplicity six on an odd abelian clock

Use the [near-crown multiplier theorem](https://github.com/eliottcassidy2000/math/blob/b6a9031a911c2cd857bd953f4bb2038f85ebd28b/research/gilbreath-near-crown-general-multiplier-and-paley11.md). Here A^-C=2J+6[0], |A|=8, A⊆C, and residual height 2<3 permits p=3. The clock is odd, so even though gcd(8,6)>1, centering by division by 8 is legitimate and kills the translation. Also 3∤N by torsion exclusion. The centered A generates the group: an outside coset of its generated subgroup H would require 8|2|H|, impossible for odd H.

The [orbit and elementary-divisor sieve](https://github.com/eliottcassidy2000/math/blob/2e0476e30e2ea6b5789231caa4546066175e3b8d/research/gilbreath-odd-shore-crown-classification-11-13-15.md), using multiplier 3, rep-order gcd(n,24)=1 and complementary size (2N+6)/8, leaves exactly four rows. There is only one fixed site, since the clock is odd:
```
G              orbit lengths     |C|
C5 × C13       1+3+4              17
C5 × C41       8                  52
C1093          1+7                274
C121 × C13     3+5                394
```
Each nonzero orbit's representative order divides 3^d−1 with exact multiplicative order d. The listed necessary types follow by taking elementary-divisor quotients of the product of the representative-order cycles and enforcing the remaining C-orbit budget. To reproduce in the linked sieve, replace base 2 by 3 in ord() and rep-order divisors; use gcd(n,24)=1; replace the N modulus and m formula by if((2*N+6)%a!==0)continue; let m=(2*N+6)/a; then run sieve(8).

A projected C is an integer fiber count vector Y in [0,g], where g is quotient fiber size, and obeys A_proj^- Y=2gJ+6[0]. The following normalized projected multisets are forced by generation and orbit structure:
- 65: quotient C13, g=5; five zeros plus the three-cycle of 1.
- 205: whole C205, g=1; the eight-cycle of 1. The representative generates the clock, so it can be scaled to 1.
- 1093: whole C1093, g=1; zero plus the seven-cycle of 1.
- 1573: quotient C11, g=143; three zeros plus the five-cycle of 1. Its five-cycle representative has order 121 in the 11-primary component because it alone generates that component.

The modulus-1009 folded systems are invertible and force Y[0]=948,834,749,710 respectively in [0,1008]. All capacities are smaller than these values and smaller than 1009. Thus no row lifts, in contrast with the existing size-eight exact-seven crown on clock 57.

```js
const check = function chk(p,g,A){const M=1009;let orb=[],idx=new Int32Array(p).fill(-1);for(let i=0;i<p;i++)if(idx[i]<0){let x=i,r=[];do{idx[x]=orb.length;r.push(x);x=x*3%p;}while(x!==i);orb.push(r)}if(A===null)A=[0,...orb[1]];if(typeof A==="number")A=[...Array(A).fill(0),...orb[1]];const n=orb.length;const H=orb.map(([x])=>{let v=new Int32Array(n+1);for(let a of A)v[idx[(x+a)%p]]++;v[n]=(2*g+(x?0:6))%M;return v;});for(let i=0;i<n;i++){let j=i;while(j<n&&!H[j][i])j++;if(j===n)return 'sing';[H[i],H[j]]=[H[j],H[i]];let v=1;while(H[i][i]*v%M!==1)v++;for(let k=i;k<=n;k++)H[i][k]=H[i][k]*v%M;for(let j=i+1;j<n;j++){let u=H[j][i];if(u)for(let k=i;k<=n;k++)H[j][k]=((H[j][k]-u*H[i][k])%M+M)%M;}}let Y=Array(n);for(let i=n-1;i>=0;i--){let v=H[i][n];for(let j=i+1;j<n;j++)v-=H[i][j]*Y[j];Y[i]=(v%M+M)%M}return {n,y:Y[0],fail:Y.find(x=>x>g),a:A};};
const a8=[1,3,9,27,81,38,114,137]; // full 3-orbit mod 205
const results=[check(13,5,5),check(205,1,a8),check(1093,1,null),check(11,143,3)];
if(String(results.map(x=>x.y))!=="948,834,749,710")throw Error("fiber");
```
This is a finite exact classification in the specified translation model, separate from the Gilbreath prime-gap conjecture.
