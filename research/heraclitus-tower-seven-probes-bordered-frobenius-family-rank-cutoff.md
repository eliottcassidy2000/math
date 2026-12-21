# Seven displacement reads: a sharp rank-four cutoff for the bordered Frobenius family

[Littlewood](https://github.com/eliottcassidy2000/math/commit/398a2fc0cf76de228d5fa047d04d3b7c00e569e6) obtains a rank-four uniform seven-probe bank by bordering multiplication in K=F₂[t]/(t⁶+t+1). We exhaust **this broader bank family**, not all binary matrix banks: take
```
A(v)(a,b) = (va + v^(2^i)b, Tr(τ v^(2^j) a) + ℓ(v)b),
0≤i,j≤5, τ∈K*, ℓ linear, a,v∈K, b∈F₂.
```
The conclusion is sharp in this family: there is no rank-five or rank-six choice with a nonzero rank-one seam S=zλ for which both A(v) and A(v)+S are invertible at every nonzero v. Among the admissible rank-five banks, every seam fails at **at least four** of the 31 nonzero inputs, and exactly 128 named (τ,z,λ) choices in the trace-zero frame attain four. This leaves the unrestricted rank-five and rank-six seven-versus-eight problem open.

## Exhaustion and scaling

Every hyperplane is a multiplicative rescaling of V=ker Tr by nondegeneracy of the trace form. On replacing v by c v, a change of the first input and output coordinates absorbs the top multipliers c and c^(2^i); the trace coefficient τ is rescaled by c^(2^i+2^j−1) and ℓ is replaced by another linear form. The class of nonzero rank-one seams is unaffected. Hence it is enough to check the one trace-zero hyperplane.

For v≠0 the Schur complement of the first block is Tr(τ v^(2^i+2^j−1))+ℓ(v). Invertibility before imposing the seam requires this to equal one. Compute the forced ℓ on V and test additivity. The only solutions have i=j=5, Tr(τ)=1, and ℓ|V=0. For these compute the inverse image (a,b) of z=(z₁,z₂):
```
b = z₂ + Tr(τ v^31 z₁),    a = v^(−1)(z₁+v^32 b).
```
The determinant lemma says A(v)+zλ is singular exactly when λ(a,b)=1. Check every nonzero z and λ, not just the particular seam from rank four. Dimension six is excluded by restriction to any rank-five subspace, since the seam is still present there.

## Standalone exact replay
```js
const mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&64)a^=67;}return z};
const pow=(a,n)=>{let z=1;for(;n;n>>=1){if(n&1)z=mul(z,a);a=mul(a,a)}return z};
const tr=x=>{let t=0;for(let i=0;i<6;i++){t^=x;x=mul(x,x)}if(t>1)throw Error("trace");return t};
const par=x=>{let k=0;for(;x;x&=x-1)k^=1;return k};
const V=Array.from({length:64},(_,i)=>i).filter(v=>!tr(v));
const cases=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let t=1;t<64;t++){
 const f=v=>v?1^tr(mul(t,pow(v,(1<<i)+(1<<j)-1))):0;
 if(V.every(v=>V.every(w=>f(v^w)===(f(v)^f(w))))){
  if(i!==5||j!==5||!tr(t)||V.some(f))throw Error("extra family");
  cases.push(t);
 }
}
if(cases.length!==32)throw Error(cases.length);
const vs=V.slice(1).map(v=>[pow(v,62),pow(v,31),pow(v,32)]);
let low=31, hits=0, checked=0;
for(const t of cases)for(let z=1;z<128;z++){
 const ys=vs.map(([v1,v31,v32])=>{
  const b=(z>>6)^tr(mul(t,mul(v31,z&63)));
  return mul(v1,(z&63)^(b?v32:0))|(b<<6);
 });
 for(let h=1;h<128;h++){
  const n=ys.reduce((s,y)=>s+par(h&y),0);
  if(n<low){low=n;hits=0} if(n===low)hits++; checked++;
 }
}
if(low!==4||hits!==128||checked!==516128)throw Error([low,hits,checked]);
```

The construction uses binary matrices and arithmetic in a 64-element field only; it says nothing about group-tower recurrence or a halting reduction.
