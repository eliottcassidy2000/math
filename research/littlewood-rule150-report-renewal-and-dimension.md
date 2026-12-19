# The Rule 150 report clock renews at zero digits

The [singular report limit](https://github.com/eliottcassidy2000/math/blob/84768a296af4a6373ea4e52224dba554e4621d15/research/littlewood-rule150-last-born-singular-report-limit.md) has an explicit renewal description. Break its binary coarse-time address into successive words 1^k0. Those words are independent and identically distributed, with

    p_k = [4·2^k − (−1)^k] / [3 λ^(k+1)],    k≥0,    λ=1+√5.

The mean block length is 5−√5. The limiting measure is exact-dimensional, of dimension H₂(p)/(5−√5) = 0.93840284685… . The limiting dimension of the corresponding Rule 90 singleton *population* clock is smaller, 0.91829583405… . For Rule 90 this is a population comparison, not a claim about the same last-born-word cohort or about cumulative distinct inventories.

## Renewal derivation

Use v=(b,c,d), D0 v=(b+2c+d,0,0), D1 v=(d,b+2c,b), and v0=(1,0,0) from the cited proof. A cylinder of length a with state v has mass ℓ(v)/λ^a, with ℓ(v0)=1. D0 resets every state to a positive multiple of v0. Consequently the conditional probability of the next block does not depend on any earlier blocks, and p_k=ℓ(D0 D1^k v0)/λ^(k+1).

Along consecutive 1 digits, b and d alternate between the two values 0 and 1, and c doubles and adds b. Therefore g_k=b+2c+d has generating function

    G(z) = (1+2z)/[(1−2z)(1+z)]
         = 4/[3(1−2z)] − 1/[3(1+z)].

Putting z=1/λ gives z G(z)=1, so the block weights sum to one. The derivative z (z G(z))' there is 5−√5. The digit-zero frequency is its reciprocal, about 0.3618034. Unlike an independent-bit law, the hazard of a zero depends on how many 1s have elapsed since the last zero.

## Dimension, not just singularity

A complete concatenation has information −sum log₂ p_k and length sum(k+1). The strong law gives their ratio H₂(p)/(5−√5). Both the run-length tail and max-run tail at a fixed horizon are exponentially bounded: in the cylinder measure the two digit probabilities are uniformly bounded away from zero by comparing the corresponding positive linear forms ℓD_i and λℓ coefficientwise. A union bound and Borel–Cantelli show that the longest constant run in the first n digits is O(log n) almost surely. The unfinished block therefore contributes O(log n) information and does not change the ratio. At level n each adjacent dyadic interval shares all but O(log n) digits of the sample's interval, since increment/decrement carries only over its final constant run. Their masses differ by at most exp(O(log n)), again by the uniform probability bounds. Comparing a real ball of radius 2^-n with the sample cylinder and the two neighboring cylinders proves the same pointwise dimension for ordinary balls.

For comparison, the Rule 90 public singleton spatial population at time t is 2^popcount(t): in compressed coordinates the Pascal polynomial factors into (1+X^(2^i)) at the 1 digits. Thus normalized population at dyadic cutoffs gives independent coarse-time digits, with P(1)=2/3. The same information calculation gives binary entropy H₂(2/3). This is complementary to [the distinct-inventory comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/5108cba88dcbed5c96f9d55a3d1f8e0835c93083/abstract-concepts/rule90-rule150-dyadic-inventory-comparison.md): here spatial multiplicities are retained, and reset occurs at a zero *address digit*, not at the midpoint of a birth-inventory band.

## Replay

```js
const l=1+Math.sqrt(5); let b=1n,c=0n,d=0n,E=0,H=0,P=0;
for(let k=0;k<250;k++){
  const g=(4n*2n**BigInt(k)-(-1n)**BigInt(k))/3n;
  if(b+2n*c+d!==g)throw Error(k);
  [b,c,d]=[d,b+2n*c,b];
  const p=Number(g)/l**(k+1);
  P+=p; E+=(k+1)*p; H-=p*Math.log2(p);
}
if(Math.abs(P-1)>1e-12||Math.abs(E-(5-Math.sqrt(5)))>1e-12)throw Error("law");
console.log({E,H,rule150:H/E,rule90:Math.log2(3)-2/3});
```
