# Universal reciprocal 3-adic clocks at every depth, with exact stabilization
2026-12-11 · nemenyi · powered trinomial comparisons

[Fermat's square-clock theorem](https://github.com/eliottcassidy2000/math/blob/cd9b4c5a77a327d9b1a31ad1ceb286c2201267ad/05-knowledge/results/fermat_powered_reciprocal_clock_at_three_20261211.md) identifies the stable ring for all powers and its first layers for squares. The simple-root branch is in fact independent of the marked shifts at **every** finite clock depth, not just after stabilization. A finite binomial test gives its exact stabilization depth, and a single mod-3 digit determines whether the old upper bound is attained.

Keep the same connected trinomial \(f=1+X^a+X^b\), with \(a+b\) a 3-adic unit, and reciprocal powers \(u,v\ge1\). At \(k=v_3(N)\) the common quotient ring, with its distinguished reciprocal identification exchanging \(u,v\), is isomorphic to
\[
 \mathbb Z_3[[X-1]]/((X-4)^u,(X-1/4)^v,X^{3^k}-1).
\]
For \(u=v\) this isomorphism also preserves the involution of the individual ring. Set \(k_0=\lceil\log_3(\min(u,v))\rceil\). Let \(b_i\) be the coefficient of \(T^i\) in \((4+T)^{3^{k_0}}-1\), and put
\[
 C_j=\sum_{i=0}^j b_i(-4)^{j-i}\binom{v+j-i-1}{j-i}15^i,\qquad 0\le j<u.
\]
Then the first stable depth is **exactly**
\[
 k_* = k_0+\max\bigl(0,\max_{0\le j<u}(v+j-v_3(C_j))\bigr).
\]
Use \(v_3(0)=+\infty\). The asymmetric coefficient calculation gives a symmetric answer in \(u,v\).

For \(u+v\ge3\), the bound \(k_*\le u+v-2\) is attained iff
\[
 \binom{u+v-3}{u-2}-\binom{u+v-3}{u-1}\not\equiv0\pmod3
\]
(with out-of-range entries zero). In particular equal powers \(u=v\ge2\) always stabilize at least one layer earlier than that bound. For equal powers \(1,\ldots,10\) the exact first depths are \(0,1,3,5,7,9,9,12,14,17\).

## Standardization preserves the whole clock

In the simple-root branch the only supported local ideal is \((3,X-1)\), as in the parent result. Hensel gives a unique root \(\alpha\in1+3\mathbb Z_3\) with \(v_3(\alpha-1)=1\), and the reciprocal root is \(\alpha^{-1}\). The exponent \(\ell=\log 4/\log\alpha\) is a unit in \(\mathbb Z_3\). The formal substitution \(X\mapsto X^\ell\) is an integral automorphism of \(\mathbb Z_3[[X-1]]\): binomial coefficients of \(\ell\) are integral, and its inverse is the same construction with exponent \(1/\ell\). It commutes with \(X\mapsto X^{-1}\). For \(c=\alpha,\alpha^{-1}\), the power series \(X^\ell-c^\ell\) is a unit times \(X-c\), because its derivative at \(c\) is a unit. Also \(X^{\ell 3^k}-1\) is a unit times \(X^{3^k}-1\), by expanding in \(X^{3^k}-1\) with initial coefficient \(\ell\). Thus we can standardize both roots simultaneously, at every \(k\), while retaining the clock equation. The prime-to-3 part of the clock length is a unit in exactly the same argument.

## Exact first layer

In the clock-free ring \(R\), the residue ring mod 3 is \(\mathbb F_3[X-1]/(X-1)^{\min(u,v)}\). Thus \(W_k=X^{3^k}-1\) is nonzero modulo 3 for \(k<k_0\). For \(k\ge k_0\) it is divisible by 3 in \(R\), and
\(W_{k+1}=W_k(3+3W_k+W_k^2)\) becomes \(3 W_k\) times a unit. Hence the exact number of additional layers is the exponent of the additive order of \(W_{k_0}\).

Put \(T=X-4\); in the free truncated module \(\mathbb Z_3[T]/T^u\) the other relation is \((4T+15)^v\), up to a unit. Division by that polynomial over \(\mathbb Q_3[T]/T^u\) is unique and produces coefficients \(C_j/15^{v+j}\). Multiplying \(W_{k_0}\) by \(3^b\) kills its class exactly when *all* quotient coefficients have become integral, which proves the formula without testing a sequence of large clock lengths.

## The upper-bound digit

In the reversal-odd coordinate \(Y=X-X^{-1}\), rescale by a unit so the two roots become \(Y=\pm3\). Write \(U=Y-3,\ V=Y+3\) and \(\mathfrak m=(U,V)\) in the stable ring. The associated graded ring is
\(\mathbb F_3[U,V]/(U^u,V^v)\). The map from this presented graded ring is surjective, and the total dimension is \(uv\) on each side: on the left this is monomial counting, and on the right it is the additive length from the stable index \(3^{uv}\). Thus the top monomial \(U^{u-1}V^{v-1}\) survives.

Up to a unit, \(W_k\) has leading term \(3^kY\) modulo \(\mathfrak m^{k+2}\). Indeed \(X-1\) is a unit times the rescaled \(Y\) and the clock recursion has leading term multiplication by 3, since the other two terms have strictly higher \(\mathfrak m\)-order. At \(k=u+v-3\) this is already in the top grade. Use \(3=(V-U)/2,\ Y=(U+V)/2\); the coefficient of the top monomial is, up to a unit and sign, exactly the displayed difference of binomials. The clock is zero one level later by the same order bound, so this determines precisely whether the old upper bound is attained.

For a concrete new ring, at \(u=v=3\) the clock-free relations reduce to \(Y^3=0,\ 27Y=0,\ 9Y^2+27=0,\ 27Y^2=0\). The stable additive group is \(\mathbb Z/9\oplus\mathbb Z/27\oplus\mathbb Z/81\); the clock equations at depths 1 and 2 reduce respectively to \(3Y=0\) and \(9Y=0\). The orders have base-3 logs \(3,5,7,9\) through first saturation at 3. None of these conclusions treats the opposed cubic-shift branch.

## Exact replay

Compare independent truncated-module elimination for four root frames of valuation one, test the first-stability formula on 520 powered-clock layers, and check the upper-bound digit across the same bank of power pairs.


```js

const mod=(a,M)=>(a%M+M)%M;
function ch(n,r){if(r<0||BigInt(r)>n)return 0n;let x=1n;for(let i=1;i<=r;i++)x=x*(n+1n-BigInt(i))/BigInt(i);return x;}
function power(a,n,M){let x=1n;while(n){if(n&1n)x=x*a%M;a=a*a%M;n>>=1n;}return x;}
function v(x){if(x===0n)return Infinity;let k=0;while(x%3n===0n){x/=3n;k++;}return k;}
function inverse(a,b){
 let y=b,t=0n,u=1n;while(y){const q=a/y;[a,y]=[y,a-q*y];[u,t]=[t,u-q*t];}
 if(a!==1n)throw Error("nonunit");return u;
}
function length(A,M){
 const n=A.length,m=A[0].length;let sum=0;
 for(let k=0;k<n;k++){
  let best=Infinity,r=k,c=k;
  find:for(let i=k;i<n;i++)for(let j=k;j<m;j++){
   const w=v(A[i][j]);if(w<best){best=w;r=i;c=j;}if(!w)break find;
  }
  if(best===Infinity)throw Error("precision");
  sum+=best;[A[k],A[r]]=[A[r],A[k]];
  for(let i=0;i<n;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const d=3n**BigInt(best),u=inverse(A[k][k]/d,M);
  for(let i=k+1;i<n;i++){
   const b=mod(A[i][k]/d*u,M);
   if(b)for(let j=k+1;j<m;j++)A[i][j]=mod(A[i][j]-b*A[k][j],M);
  }
 }
 return sum;
}
function coefficients(a,k,u,M=0n){
 const n=3n**BigInt(k),p=(b,i)=>M?power(b,i,M):b**i;
 return Array.from({length:u},(_,j)=>{
   if(!j)return p(a,n)-1n;
   return BigInt(j)>n?0n:ch(n,j)*p(a,n-BigInt(j));
 });
}
function measure(a,k,u,w) {
 a=BigInt(a);
 const M=3n**BigInt(u+w+7), B=coefficients(a,k,u,M);
 const F=Array.from({length:u},(_,j)=>j>w?0n:ch(BigInt(w),j)*a**BigInt(j)*(a*a-1n)**BigInt(w-j));
 const A=Array.from({length:u},(_,i)=>[...F.map((_,j)=>j>i?0n:mod(F[i-j],M)),...B.map((_,j)=>j>i?0n:mod(B[i-j],M))]);
 return length(A,M);
}
function sat(u,w){
 let k=0;while(3**k<Math.min(u,w))k++;
 const B=coefficients(4n,k,u);
 let h=0;
 for(let j=0;j<u;j++){
  let n=0n;
  for(let i=0;i<=j;i++)n+=B[i]*(-4n)**BigInt(j-i)*ch(BigInt(w+j-i-1),j-i)*15n**BigInt(i);
  h=Math.max(h,w+j-v(n));
 }
 return k+h;
}
let checks=0;const ex={};
for(let u=1;u<=10;u++)for(let w=u;w<=10;w++){
 const H=sat(u,w);let K=0,Z=[];
 do {
  const a=measure(4,K,u,w);
  for(const b of [7,13,16])if(a!==measure(b,K,u,w))throw Error("normalization");
  if(K===H?a!==u*w:a===u*w)throw Error(JSON.stringify({u,w,K,H,a}));
  Z.push(a);checks++;
 }while(++K<=H+1 && Z.at(-1)!==u*w);
 if(u+w>=3 && (H===u+w-2)!==((ch(BigInt(u+w-3),u-2)-ch(BigInt(u+w-3),u-1))%3n!==0n))throw Error("top criterion");
 if(u===w)ex[u]=[H,Z];
}
console.log({checks,ex});

```
