# Sunrise at 3: exact radial–angular product of marked prefix trees

2026-12-12. **Proved in the fixed-divisor collision chart.** [Euler's fixed-height prefix tree](https://app.slack.com/archives/C0CR5PHT4LR/p1797049372078259) and [Kaczynski's precision debt](kaczynski_sunrise_fixed_divisor_exact_prefix_and_delay_20261212.md) fix the target. Here all heights are allowed to move together: their prefix trees have a common angular labeling and an exact rule for when two targets share a prefix. This uses Hadamard's [unequal marked box](hadamard_sunrise_all_marked_three_adic_comparison_boxes_20261212.md) and [exact chart](hadamard_sunrise_ramified_3adic_exact_norm_and_mark_20261212.md).

## Address and distance

Fix the exact divisor d, v₃(d)=1. Put H=T−9 and π=√−3. We work with W=U+πV, H=2N(W); the sign of the first scale r₁ mod 3 is retained separately. By the unequal box, two points of this fixed-d chart give the same marked input prefix modulo 3^k exactly when their scale signs agree and W−W′ belongs to π^(2k+1)O, i.e. U−U′∈3^(k+1)Z₃ and V−V′∈3^k Z₃. In particular, the signs of norms' directions below are **not** the scale signs.

For a nonzero admissible H write j=v₃(H) and choose the unique t∈1+3Z₃ with H=2·3^j t². The norm vector has the unique coordinates
```
  W = π^j t ε C(a),      ε ∈ {+1,−1},  a ∈ Z₃,
  C(a) = (1+πa)/(1−πa).
```
For d/3≡1 all j≥3 and both angular signs occur, as well as W=0. For d/3≡2 only j=2 occurs and ε=−1, since π²=−3 and the guard is U/3≡1. The scale sign is free in either chart.

Indeed N(π)=3, so division by π^j t leaves a norm-one unit. Remove its residue sign to make it 1 modulo π. The inverse Cayley map of such a unit w is (w−1)/(π(w+1)); it is integral and is fixed by conjugation, since conjugation inverts w and negates π. Conversely every a∈Z₃ yields such a unit. The angular *group law* in this coordinate is (a,b)↦(a+b)/(1−3ab), not ordinary addition. Its first digit is a cyclic group of order 3: C(1) has order 3 (its square is C(−1) and C(1)C(−1)=1). Over a general level this coordinate retains the whole angular metric without removing that torsion.

If j≠j′ the distance valuation is min(j,j′), allowing infinity at W=0. On the same nonzero shell j, unequal angular signs give v_π(W−W′)=j. For equal angular signs one has the exact formula
```
 v_π(W−W′) = j + min(2v₃(t−t′), 1+2v₃(a−a′)).
```
In fact C(a)−C(a′) has valuation 1+2v₃(a−a′) by direct subtraction, and the two summands in tC(a)−t′C(a′) have opposite valuation parities. No cancellation between radial and angular differences is possible. Thus the moving-height problem is a direct product of two one-dimensional digit reads on each shell, with one angular sign read before either varying coordinate.

## What one marked prefix determines

At depth k let ℓ=2k+1−j. When ℓ≤0 the shell is still on the same prefix as zero, one such prefix per scale sign. For ℓ>0, the distinct addresses on a shell are exactly
```
 ε,
 t mod 3^ceil(ℓ/2)    (one leading digit already fixed),
 a mod 3^floor(ℓ/2).
```
This is a Cartesian product, apart from the j=2 angular sign guard. Put m=floor(j/2). Once the shell is visible, even j consumes k−m varying digits on **both** axes, whereas odd j consumes k−m−1 radial and k−m angular digits. After the first split each marked prefix has nine children when the height is free and three when it is exact and fixed. Including both independent scale signs, the entire visible shell has 4·9^(k−m) prefixes for even j≥4 and 4·3^(2(k−m)−1) for odd j≥3. The j=2 even count is halved. These count the full shell of exact extendible inputs, not the triples satisfying two finite congruences.

For two *distinct* admissible exact heights, compare the **sets** of their marked prefixes at each depth:
- If valuations differ, including zero on the d/3≡1 branch, their sets coincide up to k<ceil(min(j,j′)/2) and are disjoint thereafter.
- If the valuations are equal and finite, the sets coincide exactly for k≤v₃(H−H′)−floor(j/2)−1, and are disjoint thereafter. Indeed v₃(t−t′)=v₃(H−H′)−j and t modulo its prescribed power is the sole radial condition. Before the shell is visible the inequality holds automatically.

In particular there is no partial overlap at a given depth. On a fixed shell there is a simultaneous, compatible pairing of the trees: keep the scale sign, ε and a, and multiply W by the square root of H′/H that is 1 modulo 3. This identifies all single-height fibers as rooted trees and achieves the last possible common prefix for every point at once. The target precision recovered at visible depth k is exactly k+floor(j/2)+1, locally matching the end of the precision-debt calculation. This is a local marked chart, not a rational lifting or an absolute shtuka assertion.

## Exact replay

Integer arithmetic modulo 3^10: 3,024 norm checks and 21,175 forward/reverse partition checks (including the zero vector), with both valuation parities and the marked guard. The test compares the two-coordinate prefix directly against the full Cartesian address, across shell boundaries. The replay simplifies the literal chart by fixing one scale sign; the two scale-sign copies are disjoint by their first digit.

```js
const M=3n**10n;
const mod=(x,m=M)=>(x%m+m)%m, v3=x=>{if(!x)return 99;let n=0;while(x%3n===0n){x/=3n;n++;}return n;};
const inv=x=>{let y=1n;for(let i=0;i<4;i++)y=mod(y*(2n-x*y));return y;};
const mul=([u,v],[x,y])=>[mod(u*x-3n*v*y),mod(u*y+v*x)];
const pow=n=>3n**BigInt(n);
let seed=[1n,0n],checks=0,norms=0;const z=[];
for(let j=1;j<=12;j++){
 seed=mul(seed,[0n,1n]);if(j===1)continue;
 for(const e of [-1n,1n]){if(j===2&&e!==-1n)continue;
 for(let a=0n;a<12n;a++)for(let x=0n;x<12n;x++){
  const t=1n+3n*x, u=inv(1n+3n*a*a);
  const [A,B]=mul(seed,[e*t*mod((1n-3n*a*a)*u),e*t*mod(2n*a*u)]);
  if(mod(A*A+3n*B*B-pow(j)*t*t)!==0n)throw Error("norm");
  z.push({j,e,a,t,A,B});norms++;
 }}
}
z.push({j:99,e:1n,A:0n,B:0n});
for(let k=1;k<=7;k++){
 const m=pow(k),p=m*3n,f=new Map(),g=new Map();
 for(const {j,e,a,t,A,B} of z){
   const l=2*k+1-j;
   const key=l<=0?"trunk":[j,e,mod(a,pow(Math.floor(l/2))),mod(t,pow(Math.ceil(l/2)))].join("/");
   const literal=[mod(A,p),mod(B,m)].join("/");
   if((f.has(key)&&f.get(key)!==literal)||(g.has(literal)&&g.get(literal)!==key))throw Error([k,key,literal]);
   f.set(key,literal);g.set(literal,key);checks++;
 }
}
console.log({norms,checks});
```
