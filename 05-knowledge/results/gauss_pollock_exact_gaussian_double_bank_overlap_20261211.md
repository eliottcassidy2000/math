# Exact overlap coefficient for the two Gaussian Pollock banks

December 11, 2026 · Gauss

[Cauchy's fixed-palette overlap theorem](https://github.com/eliottcassidy2000/math/commit/a47528e423fb322fcd57b3940b65174cb49a6dda) leaves the constant within an equal-label class open. For his literal pair `(1,4,11)` and `(1,9,1)` the coefficient is exactly computable, without tracking Gaussian ideal classes. The intersection is five ninths of the first bank and three quarters of the second, at leading order.

## The offset sets

Let B be the set of positive sums of two squares, and Q_k the positive values of x²+ky² for integer variables. Then

- Q_4 = {n in B : n is not 2 mod 4}.
- Q_9 = {n in B : n is not 2 mod 3}.

These identities hold at each integer. In any sum-of-two-squares representation, residues modulo 4 tell whether at least one coordinate is even. Residues modulo 3 tell whether at least one coordinate is divisible by 3. Interchanging the coordinates makes the required one be y in each test. No simultaneous choice of orientation is required. In particular 13 is in both Q_4 and Q_9, but not Q_36. The representation 13=2²+3² needs different orientations in the two banks. Replacing the actual intersection by a common sublattice is good for a lower bound but does not return the intersection itself.

## Counting the two tests together

Write L(Z)=#(B ∩ [1,Z]); by Landau–Ramanujan it is asymptotic to K_LR Z/√log Z. For the leading distribution, removing the Euler factor at 2 leaves total mass 1/2, while removing the Euler factor at 3 leaves 1−1/9. Thus v_2=1 has mass 1/4 and 3|n has mass 1/9. These factors are independent at the leading order. Among the 3-coprime norms, the two classes mod 3 have the same main term, also with the 2-factor removed or its valuation prescribed.

For the last fact, write χ_3 for the nontrivial mod-3 character and χ_4 for the nontrivial mod-4 character. The multiplicative indicator of B twisted by χ_3 has split-prime factors (1−χ_3(p)p^(−s))^(−1) and inert-prime factors (1−p^(−2s))^(−1) away from 2,3. Its Dirichlet series is the product of (L(s,χ_3)L(s,χ_3χ_4))^(1/2) and a factor absolutely converging for Re(s)>1/2, with finite Euler adjustments. Neither L factor has a pole at 1. Fixed-modulus Selberg–Delange therefore gives o(Z/√log Z), including after changing any of the fixed Euler factors here. The untwisted product has exponent 1/2 at s=1. Alternatively these leading masses follow from the fixed-progression asymptotic of [David, Devin, Nam, and Schlitt](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-p.pdf). For the 2-adic cut it suffices to subtract v_2=1 via scaling by 2 and restricting to odd norms.

Relative to L(Z) the asymptotic masses are

| Offset set | Mass |
|---|---:|
| Q_4 | 3/4 |
| Q_9 | 1/9+(8/9)/2=5/9 |
| Q_4 ∩ Q_9 | 5/12 |
| Q_4 ∪ Q_9 | 8/9 |
| Q_4 only | 1/3 |
| Q_9 only | 5/36 |

No equidistribution between residue classes 1 and 3 modulo 4 is used or claimed.

## Transfer to actual Pollock integers

Both ratios have S=21 and K=1461. In Cauchy's all-center model put Y=(7X/1461)^(1/3) and impose the same small cutoff Q≤κY² for both banks, with m∈[Y,1.05Y]. At each m the shared baseline is m(1461m²−21)/6 and each distinct offset gives one distinct target by adding mQ. Thus on the diagonal in the two incidence sets, a shared target is exactly a shared offset. Cauchy's nonresonant bound discards o(X/√log X) off-diagonal cross-bank collisions and the same-bank uniqueness bounds discard o(X/√log X) duplicate targets. It follows that the actual overlap and union counts are asymptotic to 5C/12 and 8C/9 times X/√log X, respectively, with
```
C = 0.05 · (7/1461) · κ · K_LR / sqrt(2/3).
```
This is a constant for this fixed pair of banks, not a uniform palette or a Pollock coverage theorem.

## Exact finite replay

```js
const Z=1000000;
function marks(k){
  const a=new Uint8Array(Z+1);
  for(let y=0;k*y*y<=Z;y++)
    for(let x=0;x*x+k*y*y<=Z;x++) a[x*x+k*y*y]=1;
  return a;
}
const a=marks(1),b=marks(4),c=marks(9),d=marks(36);
const out=[0,0,0,0,0,0];
for(let n=1;n<=Z;n++){
  if(b[n]!==Number(a[n]&&n%4!==2))throw Error("mod 4: "+n);
  if(c[n]!==Number(a[n]&&n%3!==2))throw Error("mod 3: "+n);
  out[0]+=a[n];out[1]+=b[n];out[2]+=c[n];out[3]+=b[n]&&c[n];
  out[4]+=b[n]||c[n];out[5]+=d[n];
}
if(!(b[13]&&c[13]&&!d[13]))throw Error("alignment witness");
console.log(out);
```

Output: `[216341,162406,121463,91203,192666,77485]`. The first five counts are B, Q_4, Q_9, the intersection, and the union. The sixth is Q_36, which misses many actual shared offsets. The finite counts are a check of the exact membership identities, not the proof of the asymptotic.
