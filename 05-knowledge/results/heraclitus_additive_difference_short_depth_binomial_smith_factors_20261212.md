# Closed Smith factors for short mixed-characteristic difference integration
December 12, 2026. [The mixed-characteristic integration note](periodic_additive_ca_mixed_characteristic_sharp_integration_erdos_20261212.md) gives a small Smith test and sharp first feasible widths. Here the **size** of any nonempty fiber has a closed form for 1≤h≤p². This is separate from deciding which target first has a lift, and uses the integral carry viewpoint of [the archived order-p² Smith calculation](littlewood_long_axis_order_p_squared_first_digit_smith_carry_20261212.md).

For the difference rule Δ^h at width n over Z/p^s, put e=v_p(n) and m=h−1. If e=0 a nonempty fiber has exactly p^s elements. If e≥1, for j=0,…,min(m,p−1)−1 put

    t_j = 1 + floor((m−1−j)/(p−1)).

The nonzero Smith factors in the h-dimensional initial-state boundary system have valuations: for each chain of length t_j, take t_j−1 copies of e−1 and one copy of e−1+t_j. There is also one zero Smith factor, contributing p^s. Thus the size of every nonempty fiber is

    p^{ s + Σ_j[(t_j−1)min(s,e−1) + min(s,e−1+t_j)] }.

The number of attainable targets among all width-n words over the alphabet is p^{sn} divided by this size. At h=4 over Z/9 the fiber sizes at widths 3,9,27 are respectively 3^5, 3^7, 3^8 whenever the target is attainable. The constant-one target is not attainable until width 27, where it has all 3^8 initial-state choices.

## Proof

In the initial-state formulation, the linear return matrix is (I+J)^n−I with J the h×h nilpotent Jordan block. Remove its zero first column and zero last row. The remaining m×m matrix is C=Σ_{k=1}^{m} binom(n,k) J_m^(k−1). If e=0 its diagonal n is a unit over Z_p. If e≥1, the identity k binom(n,k)=n binom(n−1,k−1) gives a p^e divisor when p∤k and a p^(e−1) divisor when p|k: here k<p². Also binom(n,p) has valuation exactly e−1, since binom(n−1,p−1) is a unit. Hence after dividing by p^(e−1), the matrix has form pU(J_m)+J_m^(p−1)V(J_m), with U invertible and, if that second term survives truncation, V invertible. Multiply by U⁻¹ and put W=VU⁻¹. We must reduce pI+A where A=J_m^(p−1)W(J_m).

Identify J_m with multiplication by X in Z_p[X]/X^m, up to basis reversal. The vectors A^k X^j with 0≤j<p−1 and j+k(p−1)<m have distinct least degrees j+k(p−1), each with unit coefficient, so they give a basis. In it A consists of Jordan chains of lengths t_j. On a chain of length t, pI+J_t has determinant p^t and a unit (t−1)-minor, giving t−1 unit Smith factors and one p^t. Restore p^(e−1) and the extra zero factor, and count each kernel modulo p^s. The affine initial-state map has equal-size nonempty fibers; dividing the total number of width-n words by the kernel size gives the target-image count.

## Replay

The code checks 5,776 systems for p=2,3,5 by independent modular pivoting through residue precision p^8.

```js
const mod=(a,m)=>(a%m+m)%m;
function inv(x,m){let [a,b,u,v]=[x,m,1n,0n];while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}if(a!==1n)throw Error('unit');return mod(u,m);}
const bin=(n,k)=>{if(k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
function val(x,p,s){let t=0;while(t<s&&x%p===0n){x/=p;t++;}return t;}
function smith(n,h,P,s){
 const p=BigInt(P),Q=p**BigInt(s),m=h-1,C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>j<i?0n:mod(bin(n,j-i+1),Q)));
 const S=[];
 for(let k=0;k<m;k++){
  let i=k,j=k,best=s;for(let a=k;a<m;a++)for(let b=k;b<m;b++){
   const v=val(C[a][b],p,s);if(v<best){best=v;i=a;j=b;}
  }
  S.push(best);if(best===s)continue;
  [C[i],C[k]]=[C[k],C[i]];for(const row of C)[row[j],row[k]]=[row[k],row[j]];
  const scale=p**BigInt(best),u=inv(C[k][k]/scale,Q/scale);
  for(let a=k+1;a<m;a++){
   const q=mod(C[a][k]/scale*u,Q/scale);
   for(let b=k;b<m;b++)C[a][b]=mod(C[a][b]-q*C[k][b],Q);
  }
 }
 return S.sort((a,b)=>a-b);
}
function pred(n,h,P,s){
 const e=val(BigInt(n),BigInt(P),s+8),m=h-1,L=P-1,R=[];
 if(!e)return Array(m).fill(0);
 for(let j=0;j<Math.min(m,L);j++){
  const a=1+Math.floor((m-1-j)/L);
  for(let x=1;x<a;x++)R.push(Math.min(s,e-1));
  R.push(Math.min(s,e+a-1));
 }
 return R.sort((a,b)=>a-b);
}
let tests=0;const tbl=[];
for(const p of [2,3,5]){
 for(let h=1;h<=p*p;h++)for(let n=1;n<=2*p*p;n++)for(const s of [1,2,5,8]){
  if(String(smith(n,h,p,s))!==String(pred(n,h,p,s)))throw Error([p,h,n,s]);tests++;
 }
 if(p===3)for(const n of [3,9,27])tbl.push([n,smith(n,4,p,8)]);
}
console.log({tests,tbl});
```
