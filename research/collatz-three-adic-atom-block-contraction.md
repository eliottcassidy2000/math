# Deep ternary table addresses anti-concentrate by blocks

Use positive odd seeds on either sign rail, with natural density as the probability measure. After h odd-to-odd hops the 3^h-normalized table residue is independent of the initial table mark, by the [local-memory theorem](https://github.com/eliottcassidy2000/math/blob/ec790a34ad80e45ce9ef55a122d580d62316615b/research/collatz-prime-local-clock-memory-cutoff-and-one-way-independence.md). Write M_h for its largest point mass. Then
```
2^(-h) ≤ M_h ≤ C (0.538248)^h .
```
The exact two-digit mass is M₂=22/63, less than the elementary (2/3)² bound obtained by multiplying one-digit maxima. The bound concerns seed density, not a deterministic orbit frequency.

## Block inequality

After multiplying the table mark by the sign, either rail has transition
```
x ↦ (3x+1)2^(-a) + 1
```
with independent a≥1 of weight 2^(−a) in seed density. This also explains why both signs have the same maximal atom. The last k inputs determine the final residue modulo 3^k without the old x. For each fixed last block compatible with a given target modulo 3^(h+k), its affine slope is 3^k times a unit. It requires precisely one older residue modulo 3^h. Taking its probability at most M_h and summing the compatible last blocks yields M_(h+k)≤M_h M_k. Conversely the all-ones clock word has weight 2^(−h) and lands at −3 modulo 3^h from every start, since −3 is its affine fixed point and the initial difference is multiplied by (3/2)^h. These inequalities also give existence of the limiting exponential rate, by subadditivity of log M_h.

## Exact finite arithmetic

The order of 2 modulo 3^h is P=2·3^(h−1). Reduce a to 1,…,P with exact weight 2^(P−a)/(2^P−1). The recurrence below applies h steps, from any fixed starting residue. At h=2 the vector in residues 0 through 8, on denominator 63, is (16,0,2,4,0,8,22,0,11). At h=5 the maximum is at residue 240 and is less than 0.0451761, giving the stated bound by five-digit blocks, with a constant for the leftover digits.

```js
function atom(h) {
  const m=3**h, P=2*3**(h-1), HD=(1n<<BigInt(P))-1n;
  const inv=[1], half=(m+1)/2;
  for (let j=1;j<P;j++) inv.push(inv[j-1]*half%m);
  let v=Array(m).fill(0n); v[0]=1n;
  for (let j=0;j<h;j++) {
    const w=Array(m).fill(0n);
    for (let a=1;a<=P;a++) for(let x=0;x<m;x++) {
      const y=((3*x+1)*inv[a%P]+1)%m;
      w[y]+=v[x]*(1n<<BigInt(P-a));
    }
    v=w;
  }
  const r=v.reduce((best,p,i)=>p>v[best]?i:best,0);
  return {v,r,den:HD**BigInt(h)};
}
const b=atom(2), c=atom(5);
if (b.r!==6 || 63n*b.v[6]!==22n*b.den) throw Error("mod 9");
if (c.r!==240 || 10000000n*c.v[240]>=451761n*c.den) throw Error("mod 243");
```

A simultaneous endpoint mark at depth h requires residue zero before the hop and halving clock a≡3^(h−1) mod 2·3^(h−1) on that hop. Independence from the previous h inputs gives probability at most M_h·2^(−3^(h−1))/(1−2^(−2·3^(h−1))). This is a finite-dimensional firing probability and makes no claim that a fixed seed realizes it.
