# The exceptional 19-adic shared-index Pollock fibers

In the [shared five-index congruence chart](https://github.com/eliottcassidy2000/abstract-structures/blob/011696a6e7c43062dbfad014c68a0b0074445767/concepts/pollock-local-vs-global/shared-fifth-index-joint-target-fibers.md), the shared index sum h is recovered from the targets by h=O−4T. With quartet norm zero modulo 19^k, the fiber is the image of
```
P_h(a)=19a³−8ha²+h²a.
```
Here is the exact count at all powers of 19, including nonunit h. The limiting fraction of admissible target pairs is **4907/10860 ≈ 45.184%**. Both separate target projections remain full; this is the shared-index modulus chart only.

Put v=min(v₁₉(h),k) and p=19.

**Unit h (v=0).** The fiber size is
```
9 p^(k−1) + 1 + 9 sum_{j≥1, 2j<k} p^(k−2j−1).
```
Modulo p the map is quadratic: nine image residues have regular preimages, and one is critical. The nine regular residues lift in full. The derivative has a unique root a₀ over Z₁₉ (its derivative is a unit at the mod-p critical point). In that critical ball the exact expansion is P_h(a₀+u)=P_h(a₀)+A u²+19u³ with A=57a₀−8h a unit. The change of variable u ↦ u√(1+19u/A) bijects pZ₁₉ onto itself; this follows by Hensel, since the square root is the one congruent to 1 and the change of variable is the identity to first order. The critical values are therefore a translate of unit times the squares of multiples of p. Count zero and each even nonzero valuation 2j≥2 to obtain the formula.

**Nonunit h (v≥1).** The fiber size is
```
6 sum_{0≤j<v−1, 1+3j<k} p^(k−2−3j)
  + { 13 p^(k−3v+1), if 3v−2<k; 1 otherwise. }
```
For v₁₉(a)=j<v−1 the cubic term dominates, with output valuation 1+3j. After dividing by p^(1+3j), the unit leading residue is a nonzero cube. Exactly six such residues exist and each lifts in full by the unit derivative.

The exceptional last stratum starts one level *before* the expected a divisible by h. Write a=p^(v−1)u and h=p^vH for H a unit. After dividing by p^(3v−2) the polynomial becomes u³−8Hu²+19H²u. Scaling u by H reduces its mod-19 image to that of w³−8w². That cubic has **13** image residues, every one with a regular preimage. This can be checked directly by enumerating 19 field points; Hensel gives the 13 full classes at every remaining depth. The preceding strata have strictly lower, distinct valuations. If the last stratum begins past the available precision, it contributes only zero, which also covers h=0 modulo p^k.

## Limiting pair fraction

A Haar-uniform h has valuation v with probability (1−1/p)p^−v. For v=0 the limiting fiber fraction is 9/p+9/[p(p²−1)]; multiplying by the unit probability gives 9/20. The low-a-valuation contributions for v≥1 sum to 6/(p⁴−1): the j-th stratum occurs when v≥j+2, and its image fraction is 6p^(−2−3j). The last strata sum to 234/(p⁴−1) from the geometric series in p^−4. Consequently the joint limit is 9/20+240/(19⁴−1)=4907/10860. The same valuation method also checks the previously reported [7-adic fraction 91/300](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-pollock-shared-five-index-joint-target-obstruction.md).

## Exact replay

Scaling a unit multiple of h scales each image by a unit cube, so one representative per valuation suffices. The replay checks 41 fibers at 7 and 19, and certifies the regular-preimage assertion at 19 directly.

```js
const reg=new Map();
for(let x=0;x<19;x++){
 const v=((x*x*(x-8))%19+19)%19;
 reg.set(v,(reg.get(v)||false)||((3*x*x-16*x)%19!==0));
}
if(reg.size!==13||[...reg.values()].some(x=>!x))throw Error("19 residue image");
function C(p,k,v){
 let ans=0,j=0;
 if(p===7){
  for(;j<v&&3*j<k;j++)ans+=2*7**(k-3*j-1);
  const m=k-3*v;return ans+(m<=0?1:2*7**(m-1)+7**Math.max(0,m-2));
 }
 if(v===0){
  ans=9*19**(k-1)+1;
  for(let j=1;2*j<k;j++)ans+=9*19**(k-2*j-1);
  return ans;
 }
 for(;j<v-1&&1+3*j<k;j++)ans+=6*19**(k-2-3*j);
 const m=k-(3*v-2);
 return ans+(m<=0?1:13*19**(m-1));
}
let N=0;
for(const p of [7,19])for(let k=1;k<=(p===7?6:4);k++)for(let v=0;v<=k;v++){
 const M=p**k,B=BigInt(M),h=BigInt(v===k?0:p**v),S=new Set();
 for(let a=0n;a<B;a++)S.add(Number((a*(19n*a*a-8n*h*a+h*h)%B+B)%B));
 if(S.size!==C(p,k,v))throw Error([p,k,v,S.size,C(p,k,v)]);
 N++;
}

if(N!==41)throw Error("fiber count");
```

## Exact finite-depth excess: periods two and three

The [independent exceptional-prime calculation](https://github.com/eliottcassidy2000/math/blob/7d465ec0974e03a384138a7f819fdc5ee031cc81/research/hadamard-pollock-shared-target-prime-power-exceptions-seven-nineteen.md) gives the limiting densities and fiber laws. Summing the finite rather than infinite geometric series gives these closed formulas for the **normalized joint image** D_p(k) at depth k≥1.

At 19 put n=⌈(k+2)/3⌉ and let Aₖ=189/380 for even k, 351/380 for odd k. Then
```
D_19(k) = 4907/10860 + Aₖ·19^(−k)
                       + 19^(−k−n) − 19^(−4(n−1))/543.
```
The unit-h square branch contributes the alternating Aₖ: once the first excluded square valuation is 2⌈k/2⌉, its omitted normalized tail is 19/(2·20) times 19^(−2⌈k/2⌉); the zero value adds 19^−k. Multiply by the unit-h probability 18/19. For the nonunit h, the terminal zero begins at v≥n and contributes 19^(−k−n). The omitted head contributions start at j=n−1 and the omitted nonunit terminal cubic contributions at v=n. These are two tails with ratio 19^−4; together they subtract 19^(−4(n−1))/543. In particular the leading error has **period two**, while the remaining error is smaller and depends on k modulo three after accounting for its overall scale.

At 7 put n=⌈k/3⌉. Then
```
D_7(k) = (91/300)(1−7^(−4n)) + 7^(−k−n)
          + 1_{k≡1 mod 3} (36/343)·7^(−4(n−1)).
```
The missing head and terminal geometric tails sum to (91/300)7^(−4n); the terminal zero for v≥n adds 7^(−k−n). The only exceptional truncated band is k=3v+1: the depth-two cylinder has just one point on that first digit, instead of the full cylinder’s expected fraction. This is the last term, after weighting by the number of h of valuation v. Thus here the convergence error is of order 7^(−4k/3), with a **period-three** multiplier. In particular, at 7 there is no analogue of the square branch's larger 19^−k term.
