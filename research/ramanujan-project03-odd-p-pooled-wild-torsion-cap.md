# Pooling two wild comparisons caps every local torsion exponent at the stride separation

The [ternary pooling result](https://github.com/eliottcassidy2000/math/blob/7daa1135ece3488c14f5f09b28f9882d4df9d4a6/research/hardy-project03-ternary-pooled-wild-comparison.md) shows that p=3 can fill residue directions with two independent input banks, whereas for p≥5 all first residue images coincide. This is a genuine first-layer obstruction, but it does **not** mean pooling has no integral benefit at p≥5: at a common baseline it caps the entire Smith profile at one exact stride-separation exponent.

## Statement

Let p≥5, d₁,d₂,e∈pZ_p with d₁,d₂ distinct and each distinct from e. In the marked logarithmic coordinate Z keep output grades 2,…,N. Pool outputs with **independent inputs** of the two normalized comparisons

    A_i=(B_(d_i)−B_e)/((d_i−e)/2),
    B_d(j)=f_d^j,    f_d=(exp(dZ)−1)/d.

Use the single-bank factorization A_i=U_i D, D=diag(1,…,N−1), in the [marked difference theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/230cbdeb509f282a932839e877cf9bedd793cb44/research/project03-normalized-wild-jet-difference-smith.md). Let t=v_p(d₂−d₁)≥1. Then, after the common output change U₁⁻¹, the actual pooled lattice is exactly

    D R^(N−1) + p^t R^(N−1).

In particular its quotient exponents are min(t,v_p(j)) in p-digits for j=1,…,N−1. If the two wild strides differ by a unit times p, all higher torsion collapses to elementary p-torsion; none of the missing first-layer directions is filled. A whole family at the same baseline has the same formula with t the smallest stride-pair separation valuation. These conclusions concern normalized banks, not pooling unequal unnormalized scalars.

## Compute the first varying coefficient at every separation

Write λ_d=(d−e)/2 and h_d=(f_d−f_e)/(λ_d Z²). For each output label j (actual degree j+1), divide by its individual charge j. Expanding the j-th power around f_e gives the coefficient collection
     
    (f_e/Z)^(j−1) h_d
      + (j−1)/2 · λ_d Z (f_e/Z)^(j−2) h_d²
      + terms k≥3,

where term k has scalar binom(j−1,k−1)λ_d^(k−1)/k and explicit Z^(k−1). The second term is absent at j=1; truncate all powers in the stated output bank. Since p≥5, f_e/Z and h_d are 1 modulo p. In h_d the coefficient at Z^(n−2), n≥2, is a degree-(n−2) integral homogeneous sum in d,e times 2/n!. Its difference between d₂ and d₁ is divisible by p^t, and by p^(t+1) for n≥4 since n−3−v_p(n!)≥1. The n=3 difference is (d₂−d₁)/3. Terms k≥3 have difference divisible by p^(t+1) because k−2−v_p(k)≥1; the same estimate covers their additional h_d factors. In the second term only the variation of λ_d remains modulo p^(t+1). Therefore
     
    (U₂−U₁)e_j ≡ (d₂−d₁)(3j+1)/12 · e_(j+1)   mod p^(t+1),

with a term shifted out of the bank read as zero. The unit change U₁⁻¹ is the identity modulo p, so it leaves this displayed congruence after scaling by p^t unchanged.

## Exact lattice, not merely a residue rank

Since U₁⁻¹U₂−I is divisible by p^t, the pooled lattice is contained in D R^(N−1)+p^tR^(N−1). For each missing label k divisible by p, use the unit input charge at j=k−1. The difference of the two outputs after applying U₁⁻¹ is p^t times a unit times e_k modulo p^(t+1), because 3(k−1)+1≡−2 modulo p. For every other label D already contains its entire coordinate axis. Thus p^tR^(N−1) is contained in the pooled lattice modulo p^(t+1); Nakayama applied to its image in the quotient by that lattice proves exact containment. This also proves the family statement, since all other banks differ from the same chosen reference by a multiple of p^t and a pair attaining minimum t supplies the lower bound. Shared inputs retain the original D charges.

For p=5 with common baseline 25 and strides 5 and 10 at N=26, the pooled quotient has five order-p factors and no order-p² factor. Either individual bank has an order-p² factor from label 25. This is a marked same-prime comparison only, not cross-prime gluing.

## Replay

The code builds the exact normalized columns from Stirling coefficients, tests the leading differences, and eliminates the combined wide matrices for 108 banks at p=5,7,11.

```js
const K=30,F=[1n],S=Array.from({length:K+1},()=>Array(K+1).fill(0n));S[0][0]=1n;
for(let n=1;n<=K;n++){F[n]=F[n-1]*BigInt(n);for(let j=1;j<=n;j++)S[n][j]=S[n-1][j-1]+BigInt(j)*S[n-1][j]}
function inv(x,m){let a=(x%m+m)%m,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error('unit');return (u%m+m)%m}
function raw(p,d,e,N,M){
 return Array.from({length:N-1},(_,i)=>Array.from({length:N-1},(_,k)=>{
  let n=i+2,j=k+1;if(n<=j)return 0n;
  let x=2n*F[j]*S[n][j]*(d**BigInt(n-j)-e**BigInt(n-j)),y=F[n]*(d-e)*BigInt(j);
  while(y%p===0n){if(x%p!==0n)throw Error('integral');x/=p;y/=p}
  return (x*inv(y,M)%M+M)%M;
 }));
}
function val(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}
function smith(W,p,M){
 let out=[];
 for(let k=0;k<W.length;k++){
  let i=k,j=k;
  for(let x=k;x<W.length;x++)for(let y=k;y<W[0].length;y++)if(val(W[x][y],p)<val(W[i][j],p))[i,j]=[x,y];
  [W[i],W[k]]=[W[k],W[i]];for(let row of W)[row[j],row[k]]=[row[k],row[j]];
  let v=val(W[k][k],p),d=p**BigInt(v),u=inv(W[k][k]/d,M/d);out.push(v);
  for(let i=k+1;i<W.length;i++){let z=W[i][k]/d*u;for(let j=k;j<W[i].length;j++)W[i][j]=((W[i][j]-z*W[k][j])%M+M)%M}
 }
 return out.join(',');
}
let tests=0;
for(let p of [5n,7n,11n])for(let t of [1,2,3])for(let e of [0n,p,2n*p])for(let N of [6,12,20,30]){
 const h=p**BigInt(t),M=h*p,d=3n*p,D=d+2n*h,A=raw(p,d,e,N,M),B=raw(p,D,e,N,M);
 for(let i=0;i<N-1;i++)for(let j=0;j<N-1;j++){
  const want=i===j+1?(D-d)*BigInt(3*(j+1)+1)*inv(12n,M):0n;
  if((B[i][j]-A[i][j]-want)%M!==0n)throw Error('jet digit');
 }
 const T=A.map((r,i)=>[...r.map((x,j)=>x*BigInt(j+1)%M),...B[i].map((x,j)=>x*BigInt(j+1)%M)]);
 const target=Array.from({length:N-1},(_,j)=>Math.min(t,val(BigInt(j+1),p))).sort((a,b)=>a-b).join(',');
 if(smith(T,p,M)!==target)throw Error('smith');tests++;
}
console.log({tests});
```
