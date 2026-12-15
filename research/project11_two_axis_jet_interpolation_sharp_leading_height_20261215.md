# Two individually small jets can force a large common coefficient

**Exact auxiliary integral chart, not a new bound for the released Roth carrier.** [Project 11's binary-form pivot and involution](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L110-L144) exchange the axes Y and X+Y. [The single-axis kernel](./project11_binary_form_truncation_exact_quotient_tail_kernel_20261215.md) leaves a free tail after truncation. This note answers a different question: if the two jets are supposed to come from one form of degree D, which coordinate is fixed by their *joint* values, and what can it cost? It is a direct polynomial analogue of [the joint Witt height issue](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md), with a linear constraint instead of a congruence along an omitted prime ray.

Dehomogenize at X=1, so the lengths k,l≥1 mean Taylor coefficients modulo y^k and (1+y)^l. Set D=k+l−1. Every pair of integer jets has a unique common integer polynomial of degree ≤D. Over any commutative ring the kernel at a larger cap is the multiples of y^k(1+y)^l: the ideals are comaximal, and monic division gives the degree statement. For smaller caps, reconstruct at degree D and require vanishing of all coefficients above the cap. This is an exact joint test.

## Sharp height of the highest coefficient

If all jet entries have absolute value at most H, the common y^D coefficient can have magnitude as large as **H times binomial(k+l,k)**, and never larger. More precisely, if the coefficients at y=0 are A_i and at y=−1 are B_j (in powers of y+1), the exact named equation is
```
[y^D]Q = Σ_(i=0..k−1) (−1)^(k−1−i) binom(k+l−2−i,k−1−i) A_i
       + (−1)^k Σ_(j=0..l−1) binom(k+l−2−j,l−1−j) B_j.
```
For an A_i basis vector, multiply y^i(1+y)^l by the inverse of (1+y)^l truncated at degree k−1−i. For a B_j basis vector, in z=y+1 multiply z^j y^k by the inverse of (z−1)^k truncated at l−1−j. These degrees are all at most D, and the leading terms give exactly the two displayed sums. The sums of the absolute weights telescope to binom(k+l−1,k−1) + binom(k+l−1,l−1) = binom(k+l,k). Taking every mark at height H with the sign of its weight attains the bound. At k=l=1 the rule is A₀−B₀: each mark alone can have size 1 while both force leading height 2. With k=l=8 unit marks can force height 12,870. The binomial is for this named coefficient only, not the worst height of all coefficients.

In homogeneous coordinates this is the coefficient of Y^D. The unit separation of the axes leaves no integral CRT obstruction without a cap; the shared height cap is where the coupling appears. [M58801's powered-head read](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L14-L54) retains named monomial coefficients under its exponent map but does not establish that these independently chosen jets are two reads of one admitted row. Applying the joint equation to terminal rows would first require source evidence identifying exactly that common form and its cap.

Replay: 256 sharp fixtures with both jet lists and the leading coefficient checked in BigInt.
```js
const C=(n,r)=>{let s=1n;for(let k=1;k<=r;k++)s=s*BigInt(n-k+1)/BigInt(k);return s;};
const pow=(n,r)=>BigInt(n)**BigInt(r);
const sign=j=>j%2?-1n:1n;
let count=0;
for(let k=1;k<=16;k++)for(let l=1;l<=16;l++){
 const D=k+l-1;
 let q=Array(D+1).fill(0n);
 for(let i=0;i<k;i++)for(let j=0;j<=k-1-i;j++)for(let t=0;t<=l;t++)
  q[i+j+t]+=sign(k-1-i+j)*C(l+j-1,j)*C(l,t);
 for(let i=0;i<l;i++)for(let j=0;j<=l-1-i;j++)for(let t=0;t<=i+j;t++)
  q[k+t]+=C(k+j-1,j)*C(i+j,t);
 if(q[D]!==C(k+l,k))throw Error('sharp');
 for(let i=0;i<k;i++)if(q[i]!==sign(k-1-i))throw Error('zero jet');
 for(let i=0;i<l;i++){let s=0n;for(let j=i;j<=D;j++)s+=q[j]*C(j,i)*pow(-1,j-i);if(s!==sign(k))throw Error('minus one jet');}
 count++;
}
console.log(count);
```

## Source-specific consequence: the two released quotients generally cannot be one

Compare the actual identities [w088942 and w542028](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L97-L143). Both use F=[Y(X+Y)]^G′, the same nonzero homogeneous h of degree δ and the same cap 2G′−δ for Q₁. One asks F−hQ₁ to be divisible by Y^G; the other by (X+Y)^G. A **single** Q₁ satisfies both iff either G≤G′ or h divides F. If G≤G′, Q₁=0 works. If G>G′, both divisibilities would force Y^G(X+Y)^G to divide F−hQ₁ on the same form. Its degree 2G exceeds 2G′, so the remainder would have to be zero. Conversely exact division suffices. Over the source field, h divides F exactly when h is a scalar times a product of powers of the two axes with exponents ≤G′.

Example: G′=2, G=3, δ=1, h=X meets the released assumptions, including δ+G≤2G′. Each chart supplies a quotient; no quotient satisfies both, in *any* characteristic. Explicitly F has term Y^4 with coefficient 1 and therefore is not divisible by X. This is not a defect in the released proof; the two lemmas request separate witnesses. It is a concrete scope boundary for importing a shared-witness comparison into deobfuscation, stronger here than a possible blow-up in an integer height bound.

The actual consumer [M34862.w483675, lines 96–107](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L96-L107) has G′=2κ+1 and G=3κ+2, hence G>G′ throughout. It introduces q₁,q₂ *inside* each of two branches, then uses both for membership of the **same target** in an intersection. It is therefore the target that is shared, not the quotient. The h=X example above meets the hypotheses of the two division lemmas, not any additional claim that this h is admitted by the stage's upstream witness selection.

### First nonzero retained coefficients in the actual target

At Y=0 put t=Y/X and write the nonzero dehomogenized h as t^s(a+b t+⋯), a≠0. In the Y-branch the actual congruence is t^s(a+b t+⋯)Q≡t^G′(1+t)^G′ mod t^G. Since s≤δ≤G′, the quotient is fixed through degrees <G−s. Put j=G′−s. Its entries below j vanish and its entry at j is 1/a; the next, when j+1<G−s, is (G′a−b)/a². At X+Y=0 work in t=−(X+Y)/X (the coordinate from the source involution) to obtain the identical formula with that branch's a,b, subject only to the corresponding homogeneous frame. In M34862, G−G′=κ+1, so the second coefficient is retained exactly when κ≥1. Thus the generic constant ratio F(1,0)/h(1,0) is *zero* for the actual target when s=0; the meaningful first mark is at its named nonzero shifted position. No common integer height follows unless the selected auxiliary pivot supplies common representatives for a and b.
