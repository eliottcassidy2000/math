# The capped nonzero-parity 216-error branch also fails when its parity normal has zero excess

**Superseded as a bound.** [Littlewood’s unrestricted proof](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) closes the 64-row problem at **224**. This note is retained as a diagnostic of the older 216-error aggregate relaxation. In the notation of the [divisible-length reduction](https://github.com/eliottcassidy2000/math/blob/0d939497f46854d3e5cfec27ae8c794be338bfb5/research/additive_seam_64_divisible_lengths_216_floor.md), if an actual 216-error seam has \(a_h\le4\) for every nonzero normal \(h\), its directional parity \(\ell\) must be nonzero, and **\(a_\ell\ge1\)**. The zero-parity case was [previously excluded](https://github.com/eliottcassidy2000/math/commit/d46a7b57b4ff6ef87caf8ef00477a0e432e276f6). No claim is made here when \(\ell\ne0\) and \(a_\ell>0\), or when some \(a_h>4\).

## Force a translated hyperoval from equality

Suppose \(\ell\ne0\) and \(a_\ell=0\). There are \(\sum a_h=72\) columns from the opposite-half excess and eight extra copies of \(\ell\) in the divisible code. Let \(W(d)\) be its 16-divisible weight for \(d\in\mathbb F_2^6\). The quadratic \((W-32)(W-48)\) is nonnegative at all possible weights; the zero word alone contributes 1536 before averaging over 64 inputs. Its mean is \(\operatorname{Var}W-64\), since \(\mathbb EW=40\). So \(\operatorname{Var}W\ge88\), or \(\sum a_h^2+64\ge352\), using independence of the evaluations at any two distinct nonzero normals. On the other hand \(\sum a_h^2\le4\sum a_h=288\). There is equality; all \(a_h\) are 0 or 4 and every nonzero \(d\) has \(W(d)=32\) or 48.

Divide the multiplicity multiset by four, obtaining a length-20 multiset \(c\) with one double column at \(\ell\) and 18 single columns. For every nonzero \(d\), \(\widehat c(d)=20-2W(d)/4\in\{4,-4\}\). Translate all columns by \(\ell\); the transformed multiset is \(2\delta_0+1_S\) and the same two values occur at nonzero characters, since translation changes only their signs. Thus \(\widehat{1_S}(d)\in\{2,-6\}\) and \(S\) is a binary projective [18,6] two-weight set with weights 8 and 12. By the [classification, Table 1 and Example 10](https://www.mdpi.com/2227-7390/12/22/3555), it is the projective hyperoval chart used in the previous proof, after a binary change of coordinates. In these coordinates the old excess support is \(U=S+\ell\), with \(\ell\notin S\) since the old multiset had no zero column.

## The degree parity cannot lift any shifted equality case

Let \(D(x)\) be the bad degree of vertex \(x\). Its parity is a constant plus \(\ell(x)\). The degree Fourier inversion from the preceding note depends only on the opposite-half totals and on the even lower bound 52 for every half, so it gives again
\[
 8D(x)=54+\sum_{h\in U} b_h(-1)^{h(x)},\qquad b_h\in\{-2,-1,0,1,2\}.
\]
In particular \(\sum b_h\equiv2\pmod8\), and comparing with \(x=0\) gives
\[
 \sum_{h(x)=1} b_h\equiv 4\ell(x)\pmod8 .
\]
The right side is linear modulo 8. Modulo 4 the left side is zero, so the vector \(b\bmod2\) annihilates every linear and quadratic evaluation on \(U\). For each of the 45 permitted nonzero shifts, the replay checks that these evaluations have rank 17, with kernel the all-ones line. It also verifies some triple intersection of coordinate evaluations has odd size. If all \(b_h\) are odd, third polarization of the mod-8 formula forces that triple's weighted sum to be even, a contradiction. Specifically, taking the alternating eight-term difference of the weighted word function at \(0\) in three coordinate directions gives four times the weighted intersection; the linear right side has zero difference. If all \(b_h\) are even, divide by two: the new word formula is \(2\ell(x)\pmod4\), whose linear values are even and whose second polarization vanishes. The same rank test forces the divided coefficients to be uniformly even or uniformly odd. In either case 18 coefficients have an even sum, contradicting \(\sum b_h/2\equiv1\pmod4\).

The proof transports the zero-parity hyperoval obstruction to this particular affine translate. It leaves open whether the 64-row bracket improves beyond 216.

## Exact shifted rank and cubic certificate

```js
const par=x=>{let s=0;while(x){x&=x-1;s^=1}return s};
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&4)a^=7}return c};
const cols=Array.from({length:4},(_,t)=>[1,t,mul(t,t)]).concat([[0,0,1],[0,1,0]]);
const S=cols.flatMap(v=>[1,2,3].map(k=>v.reduce((a,b,i)=>a|(mul(k,b)<<(2*i)),0)));
let cases=[];
for(let l=1;l<64;l++)if(!S.includes(l)){
  const U=S.map(h=>h^l), B={}, R=[];
  for(let i=0;i<6;i++)for(let j=i;j<6;j++)
    R.push(U.reduce((a,h,k)=>a|((((h>>i)&(h>>j))&1)<<k),0));
  for(let x of R)while(x){const j=31-Math.clz32(x);if(B[j])x^=B[j];else {B[j]=x;break}}
  let trip=null; for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
    const a=(1<<i)|(1<<j)|(1<<k);
    if(!trip && U.filter(h=>(h&a)===a).length%2)trip=[i,j,k];
  }
  cases.push({l,rank:Object.keys(B).length,even:R.every(x=>!par(x)),trip});
}
if(cases.length!==45||cases.some(r=>r.rank!==17||!r.even||!r.trip))throw Error("shift failure");

```
