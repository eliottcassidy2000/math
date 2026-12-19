# Missing eleven-column anchors have a sharp local multiplicity cap

The [corrected twelve-anchor reduction](./absolute-shtuka-projective-eleven-three-anchor-reduction.md) gives four small triangle types absent from the incumbent: determinant magnitudes (1,1,d) for d=7,8,9,10. This note does **not** exclude any of those types outright, but bounds how often each can appear using its extra prime budget. The resulting exact screen forces an incumbent anchor in every frame whose product ratio k is below **1280**, and in 1691 of the 2700 possible ratios up to the incumbent. The eight-replacement problem remains open, so none of these k values is ruled out merely by this test.

## An exceptional long edge belongs to at most one exceptional triangle

Normalize a primitive pair of determinant d≥3 to e₁,(a,d). A common unit neighbor is, up to sign, (x,1). Its other determinant can be ±1 only if dx=a±1. At most one of those two equations gives an integral x because d does not divide 2. Therefore there is at most one triangle of type (1,1,d) using a given edge of determinant magnitude d. This improvement matters: allowing nine common neighbors per edge would give a much weaker filter.

Let P=Bk with B=66,367,674,777,600,000 the [balanced local product](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) at eleven columns. Its prime exponents at 2,3,5,7 are 20,10,5,3. At p=2, the compulsory first two valuation tails sum to 20, so the count of edges divisible by 8 is at most v₂(k). At p=3 the compulsory first valuation tail is 10, so the count divisible by 9 is at most v₃(k). Edges divisible by 7 or 5 are bounded by their respective total exponents. Thus if a frame shares no incumbent anchor, its exceptional triangle counts of products 7,8,9,10 are bounded respectively by
```
3+v₇(k),   v₂(k),   v₃(k),   5+v₅(k).
```

## Multiply a pointwise lower bound with only the named exceptions

For an integer triangle product t≥11 one has
```
t ≥ 11 (12/11)^[2|t] (15/12)^[5|t] (14/12)^[7|t].
```
Check the eight divisibility cases by taking the smallest multiple of the indicated primes at least 11. The expression is valid even if several factors are present. For t=7,8,9,10 the ratio of the actual value to its displayed lower bound is respectively 6/11, 2/3, 9/11, 2/3. Under the hypothesis of no incumbent anchor these are the only triangle products less than 11. As in the corrected note, the first projective splits force at least 117,45,27 triangles divisible by 2,5,7. Multiplying the pointwise inequality, with the four exception allowances, yields
```
(B k)^9 ≥ 11^48·12^45·15^45·14^27
           ·(6/11)^(3+v₇(k)) ·(2/3)^(v₂(k)+5+v₅(k)) ·(9/11)^v₃(k).
```
The exponent on the left is nine because every edge occurs in nine triangles. Each exception ratio is below one, so using the upper count bounds only weakens the inequality. Wherever this inequality fails, the frame necessarily contains an incumbent anchor.

```js
const B=66367674777600000n,L=11n**48n*12n**45n*15n**45n*14n**27n;
const val=(k,p)=>{let a=0;while(k%p===0){k/=p;a++;}return BigInt(a);};
const forced=[],remain=[];
for(let k=1;k<=2700;k++){
 const a=3n+val(k,7), b=5n+val(k,2)+val(k,5), c=val(k,3);
 if(L*6n**a*2n**b*9n**c>(B*BigInt(k))**9n*11n**(a+c)*3n**b)forced.push(k);
 else remain.push(k);
}
if(forced.length!==1691||remain[0]!==1280||forced.at(-1)!==1823)throw [forced.length,remain[0],forced.at(-1)];
```

The [replacement methods for eleven columns](./absolute-shtuka-projective-eleven-five-column-stability.md) are exact geometric searches, whereas this screen only selects which anchor families need checking. The [original-column prime Helly obstruction](./absolute-shtuka-original-column-prime-helly-binomial-sharp.md) distinguishes absence of a named local basis from absence of all nominal bases. The [marked tournament pairing law](./frobenius-tournament-twice-odd-packet-two-adic-smith.md) is a separate example where tracking a single marked seam cuts down the allowed multiplicity. No unrestricted eleven-column minimum is claimed.
