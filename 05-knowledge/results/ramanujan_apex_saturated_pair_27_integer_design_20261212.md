# A saturated 27-contact antipodal pair forces a block design

[Nemenyi's sharp antipodal pair bound](https://github.com/eliottcassidy2000/math/commit/46f457f86c91727d92bb4239ec35b4da2b505a5a) reaches mass 1/352 at width 27. Equality has a stronger consequence than the scalar shell calculation: orient every other mask toward the marked pair, and the resulting rows are the blocks of a 4-design. In an equal-weight bank, 704 rows cannot attain the bound. At least **3520** are necessary, even with the common singleton/triple bias allowed by the Hamilton cross-moment observer. This is a bound at exact saturation, not a general minimum for a bank containing a complementary pair.

## The binary incidence matrix at equality

Let X be the random sign mask and a one of the marked antipodes. Assume just the even equations: distinct pair and quadruple products of X average to zero. Set S=a·X, so E S²=n and E S⁴=3n²−2n. Suppose n=s²+2 with positive integral s and n≥6, and put D=1+binom(n,2). Then
`E(S²−s²)²=2D`; on ±a this square is (2D)². Thus pair mass ≤1/D, with equality exactly when the other rows have |S|=s.

Condition off the pair and put Y=sign(S)(a∘X). Its sum is s, and each moment of even degree 2 or 4 is −1/(D−1): on the removed pair the relative even moments are all 1. For any fixed index set J of odd size 1 or 3,
```
s E[prod(Y_j : j∈J)]
  = sum over i of E[prod(Y_j : j∈J △ {i})].
```
The right-hand side depends only on |J|, because every involved moment is even. So all moments through degree four are invariant under relabeling, and equal those of the uniformly random sign row with s positive excess. Consequently the sets of negative entries, of size k=(n−s)/2, form a weighted 4-design: every j-set occurs with conditional probability binom(k,j)/binom(n,j) for j≤4. This is a statement about every named contact, not only the radius histogram. Conversely any such design, doubled by taking both mask orientations and given total mass (D−1)/D, together with the marked antipodes of total mass 1/D split evenly, satisfies full strength four. Indeed it matches the first four moments of the uniform shell law mixed with that pair in exactly the needed proportions.

The matrix version is literal: rows are the negative-contact incidences, and the entrywise product of any four distinct columns has a prescribed column sum. The same rows are contact lists for apex extensions of a named tournament wing. This is separate from the fixed-wing Paley variance calculation, which only reads the total signed size.

## Width 27: the 3520 barrier

If N=352m at saturation, precisely m rows are in the marked pair, and 351m are in the shell. Folding preserves multiplicities. The numbers of shell blocks through a named 1-, 2-, 3-, or 4-set are respectively
```
143m, 55m, 99m/5, 33m/5.
```
Hence 5 divides m. With full four-wise independence, E[S³−25S]=0; this odd polynomial vanishes off the marked pair, so its two signs must occur equally often. Thus m must also be even, yielding N divisible by 3520. In particular a bank of distinct masks cannot attain the pair mass exactly.

For the Hamilton reader, the distinct singleton and triple means are a common real bias b, instead of zero. Write R=Σ a_i, t=Nb, and d for the difference of the two marked multiplicities. Expanding S³−25S now gives
```
19008 d = t R(R²−25).
```
Here t is even (it is a column's signed row sum and N is even). The only candidate with N<3520 has m=5, so d is odd. The exact bound |b|≤7/708 at n=27 ([shell extremizer and named-contact audit](https://github.com/eliottcassidy2000/math/commit/4884382789f3facd44d0d70f7c5c6738faf6357f)) gives |t|≤17 when N=1760. For |R| from 1 to 27 in steps of two, the reduced denominators of R(R²−25)/19008 are
```
792, 396, 1 (zero), 792, 264, 18, 132,
792, 72, 396, 198, 264, 792, 1.
```
The only nonzero case admitting a nonzero t of that size is |R|=27, where d=±t is even. This rules out 1760 under the biased observer too. It does not prove full 3520-divisibility for biased banks of larger sizes.

At 3520, finding a 4-(27,11,66) multidesign is necessary for either observer. Its 3510 blocks become 3510 shell rows, and each marked sign is used five times; for the even moments any orientations work. For the sufficient claim on **3520** rows, the orientations still have to satisfy the odd equations. An unconditional way to remove this orientation problem is to double the design and use both orientations, giving 7040 rows if the design exists. Thus the precise criterion at 3520 is a 4-(27,11,66) multidesign **with a choice of orientations satisfying the odd equations**, not merely existence of the design.

As a control, at n=11 the same calculation forces N≥672 for full strength four: the shell is the 4-subsets of 11 contacts, and its size must be a multiple of 330. Taking one copy of each subset in each orientation gives 672 rows (330 opposite pairs and six copies of each marked sign). Here the complete design attains the lower bound without an extra orientation check.

## Exact arithmetic replay

```js
const C=(n,k)=>{let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let den=[];
for(let j=1;j<=4;j++){
  const u=351*C(11,j),v=C(27,j),g=gcd(u,v);
  den.push([u/g,v/g]);
}
if(JSON.stringify(den)!=="[[143,1],[55,1],[99,5],[33,5]]")throw Error("blocks");
for(let R=-27;R<=27;R+=2)for(let t=-16;t<=16;t+=2){
  const p=t*R*(R*R-25);
  if(p%19008===0 && Math.abs(p/19008)%2===1)throw Error("odd anchor split");
}
```
