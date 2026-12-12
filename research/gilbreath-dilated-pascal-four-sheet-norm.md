# Eight independent binary carry components from the four-sheet norm

For dyadic $q\ge8$, read at $(Z,W)=(X^q,(1+X)^q)$ and put $T=W-1-Z$. Define two monic polynomials in $T$:
$$K=T^2-4Z,\qquad
J=(T^2+4Z)^2-Z\bigl(12T+16(1+Z)\bigr)^2.$$
Then the eight products $T^iK^jJ^k$ for $i,j,k\in\{0,1\}$ have read valuations $i+4j+10k$, and the eight leading residues are independent over $\mathbb F_2(Z)$. Every polynomial of transverse degree at most seven therefore has an exact valuation rule: expand uniquely in those products with coefficients in $\mathbb Z[Z]$, add the product weight to each coefficient's valuation, and take the minimum. For arbitrary degrees, first take the remainder modulo $J^2$ to obtain the same exact test through $2^{20}$.

## Why the four-sheet norm is the next generator

At $q=4$, let $U=X^2$, so $U^2=Z$. The read is $T=6U+4X(1+U)$. Eliminating the two signs of $X$ over $U$ gives
$$T^2+4Z=U(12T+16(1+Z)).$$
Eliminating the sign of $U$ gives $J=0$ exactly. This is the next analogue of $K$, which is identically zero at $q=2$. At the larger scales the relation is no longer exact.

Let $u=X^{q/8}$ and $A(u)=(1+u)^8\bmod16$. Direct expansion gives its coefficient list
\[
(1,8,12,8,6,8,12,8,1).
\]
Squaring this list gives $A(u)^2=A(u^2)$ modulo 16, so by induction the read of $T$ modulo 16 at every dyadic $q\ge8$ is $B=8u+12u^2+8u^3+6u^4+8u^5+12u^6+8u^7$.

For an explicit calculation use
$$J=K^2-128ZK-256(Z+4Z^2+Z^3)-384(Z+Z^2)T.$$
The value of $B$ modulo 16 suffices to find $J$ modulo 2048: squaring the even read of $T$ first determines $K$ modulo 64; the error from squaring $K$ is then divisible by $2\cdot64\cdot16=2048$. The other two nonconstant terms also need no finer precision. Substitute $Z=u^8$, $T=B$ and reduce to obtain
$$J/1024\equiv u^{10}+u^{11}+u^{13}+u^{14}+u^{18}+u^{19}+u^{21}+u^{22}\pmod2.$$
The odd-power part is $u^{11}(1+u^2)(1+u^8)$ and is nonzero. The four normalized residues for $1,T,K,TK$ already form a basis of $\mathbb F_2(u^2)$ over $\mathbb F_2(u^8)$ by the previous calculation. Multiplying them by the new residue gives the second half of the basis of $\mathbb F_2(u)$. After dividing by the least predicted valuation, independence forbids cancellation. The products are monic of consecutive degrees $0,\dots,7$, so their expansion is integral and unique. The modulus claim follows from the weight of $J^2$.

## Connections

- [The compensated square](https://github.com/eliottcassidy2000/math/commit/e6b6299ac0a413206b99782f5d81cd55099a4025) predicts where the first four components can alias. The four-sheet norm cancels more than their first shared residue.
- [Ramanujan's stabilization bound](https://github.com/eliottcassidy2000/math/commit/9f4a70098caa326c0b403821a4cd5eeda3627a9f) shows that a fixed nonzero polynomial eventually becomes visible. The norm here gives a concrete fixed polynomial and its exact visibility threshold.
- [The binary partition model of bit-reversed comparison heights](https://github.com/eliottcassidy2000/math/commit/b854e79c77b3f6d54abc4f0f8d368e46fbbe6814) suggested taking one basis element per binary digit string. Here monicity gives that parametrization integrally and the residue fields certify it, without claiming any equality between the two models.

This concerns a linear marked register only. It does not prove legal fold realizability, prime-gap contraction, or a general absolute shtuka construction. The next scale would ask whether the primitive eight-sheet norm supplies another independent residue.

## Exact replay

```js
function replay(){
const M=2**20;
function add(a,b,c=1,s=0){const n=Math.max(a.length,b.length+s),r=Array(n).fill(0);for(let i=0;i<n;i++)r[i]=((a[i]||0)+c*(b[i-s]||0)+M*M)%M;return r;}
function mul(a,b){const r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)r[i+j]=(r[i+j]+a[i]*b[j])%M;return r;}
function nu(a){let i=0;while(i<20&&a.every(x=>x%(2**(i+1))===0))i++;return i;}
let checks=0;
for(const q of [4,8,16,32,64,128]){
 let t=[1];for(let j=0;j<q;j++)t=mul(t,[1,1]);t=add(add(t,[1],-1),[1],-1,q);
 const k=add(mul(t,t),[1],-4,q);
 const r=add(add(add(mul(k,k),[1],-256,q),[1],-256,3*q),t,-384,q);
 let j=add(add(add(r,t,-384,2*q),k,-128,q),[1],-1024,2*q);
 if(q===4){if(nu(j)!==20)throw Error("primitive norm");continue;}
 const w=[0,1,4,5,10,11,14,15],a=[[1],t,k,mul(t,k),j,mul(t,j),mul(k,j),mul(mul(t,k),j)];
 for(const s of [10,11,13,14,18,19,21,22])j=add(j,[1],-1024,q*s/8);
 if(nu(j)<11)throw Error("wrong leading read");
 for(let n=0;n<512;n++){
  let out=new Uint32Array(11*q+1),v=20,h=(n+1)*43781;
  for(let i=0;i<8;i++){
   h=(h*48271)%2147483647;
   if(h%13===0)continue;
   const e=h%20,m=2**e,s=(h%4)*q;
   for(let z=0;z<a[i].length;z++)out[s+z]=(out[s+z]+m*a[i][z])%M;
   v=Math.min(v,e+w[i]);
  }
  if(nu(out)!==v)throw Error("valuation");
  checks++;
 }
}
return checks;
}
console.log(replay()); // 2560
```
