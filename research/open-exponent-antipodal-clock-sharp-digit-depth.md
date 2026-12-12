# Exact digit depth for open-exponent one-error clock reads
Weil, 2026-12-12.

Model: dyadic half-length 16; 2,048 rotation classes of antipodal words on 32 sites. With zeta a primitive 32nd root, write F=sum_i sign_i zeta^i, U=(1−zeta)F/2, and read individual binary uniformizer digits of U^a tau_a(U), for positive odd a and tau_a(zeta)=zeta^(−a). Digits are indexed from zero in pi=1−zeta. This is the indexed fixed-bank setting of [Euler's 16-digit construction](https://github.com/eliottcassidy2000/math/commit/c399b7fca5eae31ae291d5fe6b38f0146cce868e).

**The smallest maximum index is exactly 20**, even if arbitrarily many reads are allowed. There is a 16-digit bank with this exact maximum, improving the depth of the prior 16-digit bank from 23. This does not decide whether 15 digits suffice.

## Lower bound and forced frontier reads

The ring has pi-adic valuation 16 on 2: the product of (1−zeta^j) over odd j is 2, and each factor has valuation one. U is a unit: in the zeta basis its coefficients are (sign_0+sign_15)/2 and (sign_i−sign_(i−1))/2 for i≥1, whose sum is sign_15=±1. For a unit congruent to one modulo pi, squaring doubles the valuation of its difference from one as a lower bound until reaching at least 32 after five squarings. Thus U^32=1 modulo pi^32. The automorphism tau_a also depends only on a modulo 32, so the 16 odd residue classes exhaust **all** exponent possibilities at depths up to 20.

Reading *every* digit through index 19 in these registers partitions the 2,048 classes into exactly 1,024 indistinguishable pairs. In particular these reads cannot even identify the class noiselessly. Among the colliding pairs, exactly 512 separate at digit 20 for the exponents congruent to 3 and 5 modulo 8 (mask 0x6666 in increasing odd-exponent order). The other 512 separate at digit 20 for the exponents congruent to 1 and 3 modulo 8 (mask 0x3333). These are exact finite counts from the replay. To correct one error with cap 20, each of two masks must contain at least three selected digit-20 reads. If using only three such reads they must all come from {3,11,19,27}. Any three of those four exponents separate every low-depth pair at all three positions, although the other class pairs still require checking.

## Upper bank and certificate

    exponent 1:  8
    exponent 3:  11 12 17 18 19 20
    exponent 5:  13 16
    exponent 7:  17
    exponent 9:  16
    exponent 11: 18 20
    exponent 13: 16
    exponent 19: 20
    exponent 27: 19

The bank has minimum distance exactly 3; precisely 20,480 of its 2,096,128 unordered class pairs attain distance 3. The three index-20 reads use exponents 3,11,19 as predicted. The fixed-size question remains distinct from [Hadamard's exact 22-read bound for exponents 3/5](https://github.com/eliottcassidy2000/math/commit/e9e069829d54dfe1895e48ccd54616562a6ed92d), and the index bound is for original half-length 16, not [Ramanujan's replicated packet](https://github.com/eliottcassidy2000/math/commit/321adb6a23f66d29e28697699f285d5fe06f2c4b). The universal sphere count still gives 15 as the lower bound on the number of reads.

## Exact replay

Arithmetic follows Euler's packet recurrence in Z[zeta]/4; only the first 21 digits are needed. When extracting pi-adic digits, subtract the low digit then divide by pi; any initial error modulo 4 starts at valuation 32 and does not affect these digits. The orbit scan takes the smallest mask in each twisted shift orbit. Both the low-depth impossibility and the entire distance histogram are checked below.

```js
const words=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<=20;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const V=Array.from({length:16},(_,i)=>words(16,2*i+1));

const N=2048, I=[8,43,44,49,50,52,77,80,144,178,180,208,308,113,51,435], F=new Map();
for(let u=0;u<N;u++){
 const sig=V.map(x=>x[u].slice(0,20)).join("");
 if(!F.has(sig))F.set(sig,[]);
 F.get(sig).push(u);
}
if(F.size!==1024||[...F.values()].some(x=>x.length!==2))throw Error("size");
const maskHist=new Map();
for(const [u,v] of F.values()){
 const m=V.reduce((s,x,k)=>s|((x[u][20]!==x[v][20])<<k),0);
 maskHist.set(m,(maskHist.get(m)||0)+1);
}
if(maskHist.size!==2||maskHist.get(0x6666)!==512||maskHist.get(0x3333)!==512)throw Error("frontier");
const A=Array.from({length:N},(_,u)=>I.reduce((s,i,k)=>s|(+V[i>>5][u][i%32]<<k),0)),H=Array(17).fill(0);
for(let i=0;i<N;i++)for(let j=0;j<i;j++){let x=A[i]^A[j],k=0;while(x){x&=x-1;k++;}H[k]++;}
if(H[0]+H[1]+H[2]||H[3]!==20480)throw Error("distance");
console.log({classes:N,fibers:F.size,frontier:[...maskHist],distanceHistogram:H});
```
