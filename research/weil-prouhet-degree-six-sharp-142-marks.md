# Degree six needs exactly 142 marks in a universal Prouhet library

Kaczynski's [general parity lower bound](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md) left degree six between 142 and 144. The lower endpoint is attained. The small switch is not taken to be a cyclotomic product: a noncyclotomic factor is allowed because some primes of the resultant cannot host a rational root of the needed order.

A switch is a polynomial with coefficients in {−1,0,1} and zero moments through degree six, equivalently divisible by (z−1)^7. A universal library has gcd of the divided jumps equal to one for **every integer radix b≥2**.

## The two switches

Use the ideal symmetric size-seven solution recorded by [Borwein, Lišonek and Percival, §1.2](https://www.daemonology.net/papers/pte.pdf), in the sign orientation A=(−51,−33,−24,7,13,38,50) and B=−A. Translate both by 51. This gives an exactly fourteen-mark polynomial P. For the large switch take Q=Π_(s∈S)(1−z^s) with S=(1,23,41,43,47,53,139). Its 128 subset sums are distinct and range from 0 to 347, so there are 128 marks of unit magnitude. Every step is odd, so each sign lies on its own parity. Its divided polynomial, up to sign, is the product of [s]_z=1+⋯+z^(s−1). The two supports can be made disjoint by translating the large switch by 103 slots; the small one starts at 0 and ends at 102. This does not add any common evaluated prime: if a prime divides b then the small divided jump is a unit because the constant term is ±1. This is a constructive width bound, not a width optimum.

## All-radix gcd certificate

After dividing P by (z−1)^7, the cyclotomic factor indices are 2,3,4,5,7,11,13,17,19, each once, with a remaining monic factor F of degree 24 up to an overall sign. For a prime step s≥23 these cyclotomic factors share no **linear** root over any F_p with [s]_z. Indeed a zero of [s]_z has exact order s unless p=s, in which case it is z=1. The other factors' nonzero roots have order dividing their given index, and their values at 1 are, in order, 2,3,2,5,7,11,13,17,19. Thus the p=s case never meets them either.

For F the exact absolute resultants with [s]_z are squares of the following positive integers:

| s | Square root | Prime factors of square root |
|---:|---:|---|
| 23 | 1 | none |
| 41 | 409 | 409 |
| 43 | 1 | none |
| 47 | 563 | 563 |
| 53 | 529 | 23,23 |
| 139 | 22467568297 | 22467568297 |

The larger prime factor is certified by ordinary trial division. For every row each listed prime p satisfies p≠s and p not congruent to 1 mod s. Hence even where the resultant is not a unit, the common factors over F_p cannot have degree one: F_p has no element of order s. This is precisely the distinction between a field-extension root and an integer radix. A modular root of both evaluated polynomials would be linear, so there is none. This proves the all-radix gcd with no finite cutoff on b.

## Sharp marks and transfer

If every switch also vanished at −1, radix two would leave the extra factor 3. For a switch not vanishing there, P(−1) is a nonzero multiple of 2^7, the difference in odd-site counts is at least 64, and the switch has at least 128 marks. No single binary switch can be universal: its divided polynomial would have absolute value 1 at every integer radix and thus be the constant ±1, but (z−1)^7 has coefficients outside {−1,0,1}. Any second nonzero switch needs at least 7 marks per sign by Newton identities (≤6 entries are determined by their first six power sums). Hence 128+14=142 is sharp.

The [local sparse-carry annihilator card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sparse-carry-annihilators-and-prime-tuple-deletion.md) needs a root at the actual integer radix, not a root over an extension; this is exactly the distinction used in the certificate. The [cap-42 fingerprint](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/research/gilbreath-cap42-prime-flag-fingerprints-for-all-moment-aliases.md) separately shows why preserved moments cannot replace named prime masks. The [writable-window atlas result](https://github.com/eliottcassidy2000/math/blob/c9215b630a3c4ff7d03391efadeab5a4af8191dc/research/prouhet-writable-window-global-optimum-and-18-slot-census.md) distinguishes mark capacity from simultaneous layout width. Neither prime weights nor a proof of Gilbreath follow from this library.

## Exact replay

The resultant is the determinant of multiplication by [s]_z on Z[z]/F using its usual power basis; the code uses fraction-free elimination.

```js
function div(a,b){let c=a.slice(),D=c.length-b.length;if(D<0)return null;let q=Array(D+1).fill(0n);for(let i=D;i>=0;i--){if(c[i+b.length-1]%b.at(-1))return null;q[i]=c[i+b.length-1]/b.at(-1);if(q[i])for(let j=0;j<b.length;j++)c[i+j]-=q[i]*b[j];}return c.some(x=>x!==0n)?null:q;}
function poly(A){let m=Math.max(...A.map(Math.abs)),p=Array(2*m+1).fill(0n);for(let i of A){p[m+i]++;p[m-i]--;}if(p.filter(Boolean).length!==14||p.some(x=>x>1n||x< -1n))return null;for(let j=0;j<7;j++){p=div(p,[-1n,1n]);if(!p)return null;}return p;}
const phi=[null];for(let n=1;n<=350;n++){let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;for(let d=1;d<n;d++)if(n%d===0)a=div(a,phi[d]);phi.push(a);}
function factor(p){let fac=[];for(let n=1;n<phi.length;n++)for(;;){if(p.length<phi[n].length)break;const q=div(p,phi[n]);if(!q)break;p=q;fac.push(n);}return [fac,p]}
const A=[-51,-33,-24,7,13,38,50];
const R0=poly(A), Z=factor(R0);if(Z[0].join()!=="2,3,4,5,7,11,13,17,19")throw "cyclotomic list";
const Qn=Z[1].map(Number);const Q=Qn.map(x=>BigInt(-x));const d=Q.length-1;
const mulX=a=>{let u=a.at(-1);return Array.from({length:d},(_,i)=>(a[i-1]??0n)-u*Q[i]);}
function det(B){let M=B.map(x=>x.slice()),s=1n,prev=1n;for(let k=0;k<M.length-1;k++){if(!M[k][k]){let i=k+1;while(i<M.length&&!M[i][k])i++;if(i===M.length)return 0n;[M[k],M[i]]=[M[i],M[k]];s=-s}const p=M[k][k];for(let i=k+1;i<M.length;i++){for(let j=k+1;j<M.length;j++){let z=M[i][j]*p-M[i][k]*M[k][j];if(z%prev)throw k;M[i][j]=z/prev}M[i][k]=0n}prev=p;}return s*M.at(-1).at(-1);}
function resultant(n){let a=Array(d).fill(0n);a[0]=1n;let u=Array(d).fill(0n);for(let i=0;i<n;i++){u=u.map((x,j)=>x+a[j]);a=mulX(a);}const M=[];for(let i=0;i<d;i++){M.push(u);u=mulX(u);}const D=det(M);return D<0n?-D:D;}

const S=[1,23,41,43,47,53,139];
let T=[0];for(const s of S)T=T.concat(T.map(t=>t+s));
if(T.length!==128||new Set(T).size!==128||Math.max(...T)!==347)throw "large switch";
for(let e=0;e<=6;e++){
 const B=A.map(a=>-a),p=(R)=>R.reduce((s,x)=>s+BigInt(x+51)**BigInt(e),0n);
 if(p(A)!==p(B))throw "moments";
}
const norms=[1n,409n,1n,563n,529n,22467568297n], Fs=[[],[409],[ ],[563],[23,23],[22467568297]];
function trial(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
for(let i=1;i<S.length;i++){
 const n=S[i],f=Fs[i-1],v=norms[i-1];if(!trial(n)||!f.every(p=>trial(p)&&p!==n&&p%n!==1)||f.reduce((s,p)=>s*BigInt(p),1n)!==v||resultant(n)!==v*v)throw [n,"norm"];
}

```
