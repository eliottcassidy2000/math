# Heron's area is the variance deficit of a three-exit clock

The [Farey atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/1e7464bd80a464658bf23b2f8ae65c6cf9a2e909) supplies a sum of independent centered Brownian exits of radii a,b,a+b. [Lagrange's cumulant result](https://github.com/eliottcassidy2000/math/commit/6211ddbcd3cdeec968256724fbca2a19bdf9e036) observes constant relative variance and split-sensitive skewness. The following is an exact reverse geometric dictionary, plus a fourth-cumulant check.

Let T be the sum of independent exit times of standard Brownian motions started at 0 in symmetric intervals with radii a≤b≤c. Radius 0 denotes time 0; at least one radius is positive. Use µ and v for mean and variance. Then
```
µ²−3v = (a+b+c)(a+b−c)(a−b+c)(−a+b+c).
```
For a nondegenerate Euclidean triangle with these side lengths the right side is 16 times area squared, so µ²−3v measures the actual area factor. The first two moments test the triangle inequality: v<µ²/3 if c<a+b, equality precisely when c=a+b, and v>µ²/3 if c>a+b. Thus, **within the family of three centered independent exit times**, the constant coefficient of variation is exactly a test for the additive-width condition, even though it cannot distinguish splits on that boundary. This does not classify arbitrary probability laws from two moments.

For an exact Farey-width clock, with standardized skew γ₁ and excess kurtosis γ₂, there is also the scale-free identity
```
γ₂ = (34/7) · (2γ₁/√3 − 1).
```
So kurtosis supplies a check on the three-exit model, not a second independent split parameter.

**Proof and inverse.** Put x=(a²,b²,c²) and P_j=Σ x_i^j. The standard exit transform is sech(r√(2s)), so the first four cumulants are P_1, (2/3)P_2, (16/15)P_3, and (272/105)P_4 by Taylor expansion of log sech. Expanding Heron's product gives P_1²−2P_2. With c the largest radius and at least one positive, its only possible zero at a triangle boundary is c=a+b, including zero-radius limits. From the first three cumulants we recover P_1,P_2,P_3 and then the elementary coefficients e_1=P_1, e_2=(P_1²−P_2)/2, e_3=(P_3−P_1P_2+e_2P_1)/3. The three squared radii are precisely the nonnegative roots with multiplicity of X³−e_1 X²+e_2 X−e_3. Conversely any three nonnegative roots produce such a clock; thus the cubic also tests whether a proposed mean/variance/third-cumulant tuple is admissible in this family.

At the Farey boundary P_2=P_1²/2, e_2=P_1²/4, and e_3=(P_3−P_1³/4)/3. Newton's next relation gives P_4=(4/3)P_1P_3−(5/24)P_1⁴. Substituting into γ₂=κ₄/v² and γ₁=κ₃/v^(3/2) proves the displayed standardized identity. These are assertions about a diffusive limit model, not about prime-gap statistics or independence of physical rails.

Independent integer replay verifies Heron's identity and the fourth identity on a finite radius grid (15,021 triples, including 405 additive-width triples). The exact proof does not rely on that grid.

```js
let checks=0,farey=0;
for(let a=0n;a<=27n;a++)for(let b=a;b<=27n;b++)for(let c=b;c<=54n;c++){
 if(c===0n)continue;
 const x=[a*a,b*b,c*c],P=j=>x.reduce((u,v)=>u+v**BigInt(j),0n);
 const [m,p2,p3,p4]=[1,2,3,4].map(P), e2=x[0]*x[1]+x[0]*x[2]+x[1]*x[2],e3=x[0]*x[1]*x[2];
 if(m*m-2n*p2!==(a+b+c)*(a+b-c)*(a-b+c)*(-a+b+c))throw Error('Heron');
 if(p4!==m*p3-e2*p2+e3*m)throw Error('Newton');
 if(c===a+b){if(24n*p4!==32n*m*p3-5n*m**4n)throw Error('Farey');farey++;}
 checks++;
}
console.log({checks,farey});
```
