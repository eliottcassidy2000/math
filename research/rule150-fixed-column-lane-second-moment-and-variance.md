# Second moment of the fixed-column Rule 150 lane count

The [mean active-lane count](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) grows as an ordinary Fibonacci number. That mean masks widening relative variation. Let M(n) count the nonconstant lanes at distance n from a public singleton, and T_k=Σ_(0≤n<2^k) M(n)^2. Then

    Σ_(k≥0) T_k x^k = x(1−2x)^2 / ((1−4x)(1−6x−4x²+40x³)).

The first values T_k are 0, 1, 6, 44, 264, 1584, 9056, 51136, 283776. If n is uniform over the dyadic distance interval, its second moment grows as (c(lambda/2)^k), where (lambda=5.3502617411ldots) is the largest root of (lambda^3-6lambda^2-4lambda+40=0) and (c=0.4703651147ldots). In contrast, the squared mean grows as a constant times (arphi^{2k}), with (arphi=(1+sqrt5)/2). Consequently the variance divided by the squared mean grows exponentially, by a factor tending to **1.0218090682 per additional dyadic level**.

This also applies to fixed aligned-shift mismatch rates and high spectral power whenever these are rescaled by the common lane factor. It is an exact fluctuation result for the additive control, not for Rule 30 or the integer Gilbreath wall.

## Proof

Use the attached adjacent marks: (a=M(n)), (b=M(n+1)), (j=operatorname{wt}(F_n(1+z)+F_{n+1}(1+z))), with Fibonacci polynomials over (mathbb F_2). The same disjoint even/odd duplication from the mean argument sends ((a,b,j)) to ((2a,j,a+b)) at (2n) and ((j,2b,a+b)) at (2n+1). Summing over the two children sends the symmetric quadratic register ((a^2+b^2,ab,(a+b)j,j^2)) by

    [ 4  0  0  2 ]
    [ 0  0  2  0 ]
    [ 2  4  2  0 ]
    [ 2  4  0  0 ].

Its initial vector at n=0 is (1,0,1,1). Let (S_k) be the sum of its first coordinate at dyadic level k. The matrix has characteristic polynomial (z(z^3−6z^2−4z+40)) and (S_0,S_1,S_2,S_3=1,6,28,152). The recurrence gives (sum S_k x^k=(1-12x^2)/(1-6x-4x^2+40x^3)). The right boundary adds (M(2^k)^2=4^k) and the left boundary (M(0)^2=0), so (T_k=(S_k−4^k)/2). Substitution gives the stated rational series.

The simple real dominant root lies between 5 and 6; the other roots are in ((-3,-2)) and ((2,4)). The residue of the rational series at (1/lambda) gives the stated positive constant. In particular (lambda>2arphi^2=3+sqrt5), since the cubic evaluates to (16-8sqrt5<0) at that point and there is exactly one larger root. The mean formula then gives the variance comparison without invoking independent lanes.

The same two-child rule gives an exact finite transfer matrix for every nonnegative integer moment by acting on homogeneous polynomials in (a,b,j). The second moment already distinguishes averaging the lanes from tracking their joint carry.

## Independent coefficient check

```js
const A=[[4,0,0,2],[0,0,2,0],[2,4,2,0],[2,4,0,0]];
function weight(x){let n=0;for(;x;x&=x-1n)n++;return n;}
let a=0n,b=1n,sum=0,row=[1,0,1,1];
for(let n=0,k=0;n<1024;n++){
 sum+=weight(a)**2;
 [a,b]=[b,(b<<1n)^b^a];
 if(n+1===2**k){
  if(sum!==(row[0]-4**k)/2)throw Error("moment "+k);
  row=A.map(v=>v.reduce((s,c,i)=>s+c*row[i],0));
  k++;
 }
}
```
