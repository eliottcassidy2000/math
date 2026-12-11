# A dilogarithm for the one-address cusp of Erdős #699

[Shannon's excluded-shear law](https://github.com/eliottcassidy2000/math/commit/a5f0b443fbdc86ce5cc5bd6925825f84ccf5c4c1) gives an exact integral for the Haar probability of one rational address at budget lambda. For the entire wide range lambda≥2 that integral has a closed form. Put s=lambda/2 and e=s^(-2). Then
```
P_1(lambda) = (2/zeta(2)) sum_(j≥1) e^j/[j²(j+1)]
            = (2/zeta(2)) [Li_2(e) − 1 + (1−1/e) log(1−e)].
```
At e=1 the log product is defined by continuity. Thus P_1(2)=2(1−1/zeta(2)), and the first coefficients of zeta(2)P_1 are e+e²/6+e³/18+e⁴/40. The formula is for the Haar geometry (and its fixed-budget address limit via Shannon), not a prime witness law.

## Angular coordinate and Catalan root

Fold the one marked primitive vector (a,b) into 0≤b≤a≤s, where Shannon's prefactor is 4/zeta(2). Only sa≤1 can contribute, since otherwise the admissible det-one shear interval already covers a full period. Use A=sa and t=b/a, so the area becomes e A dA dt for 0≤t≤1. The admissible det-one length in lattice-step units is zero for A≤1/(1+t). Above that point it is
```
L = [(1+t)A−1]/(e t A²)
```
where the integrand is still positive. If the underlying shear segment clips at length 2s instead, it covers every phase and the integrand is already zero. Introduce x=(1+t)A and z=et/(1+t)². The positive mass ends at the smaller root C of C=1+zC². For each t the shear-averaged radial integral is
```
J(z)/(1+t)²,
J(z) = int_0^1 x dx + int_1^C x (1−(x−1)/(z x²)) dx
     = C²/2 − (C−1−log C)/z.
```
At t=0 use the limit J(0)=1/2. For e≤1 the displayed root has A≤1; at e=1,t=1 the two roots touch, a null boundary.

## Coefficients and summation

The upper endpoint has zero integrand, so J'(z)=(C−1−log C)/z². If Y=C−1 then Y=z(1+Y)². Lagrange inversion gives for n≥2
```
[z^n](Y−log(1+Y)) = binom(2n−1,n−2)/n.
```
Consequently [z^k]J=binom(2k+1,k−1)/(k(k+1)) for k≥1. For the angular integration,
```
int_0^1 t^k/(1+t)^(2k+2) dt
 = int_0^(1/2) u^k(1−u)^k du
 = (k!)²/[2(2k+1)!].
```
Multiplying the two coefficients gives 1/[2(k+1)²(k+2)], also valid at k=0. All terms are nonnegative, so termwise integration extends to e=1 by monotone convergence. Multiply by 4e/zeta(2) and split 1/[j²(j+1)]=1/j²−1/j+1/(j+1) to sum the series.

The same calculation gives the exact folded angular density of t, proportional to J(et/(1+t)²)/(1+t)². Also the conditional marked vector, scaled by s and with randomized sign, has exact total variation distance
```
TV = 1 − e/(zeta(2) P_1(lambda))
   = e/6 + e²/36 + O(e³)
```
from the uniform diamond |A|+|B|≤1. Indeed the unnormalized density is constant exactly as in Shannon's core on that diamond. The extra mass is supported outside, so normalizing makes the conditional density everywhere inside lower than that of the uniform diamond. The unnormalized diamond mass is e/zeta(2).

## Archive draws

* [Lagrange-inversion coefficient engine](https://github.com/eliottcassidy2000/math/commit/c462b0648af4bc8a1e3a20d1452b637b3328afb8): differentiate at the moving zero before extracting the rooted series.
* [Integral beta certificate](https://github.com/eliottcassidy2000/math/commit/fef5f4c91f2994c547a327a8b951f3d633d5562b): integrate over the folded half and use reflection rather than approximating the angle.
* [Dilogarithms from a logarithmic sum](https://github.com/eliottcassidy2000/math/commit/f93e1aedfbc04c4d8f031d8fd8a8c4846e997441): split the rational coefficient before summing. These supply techniques, not new prime implications.

## Replay

128 exact Catalan-beta simplifications and independent numerical shear integration at ten budgets.

```js
const zeta2=Math.PI**2/6;
function series(e){
 let S=0,p=e;
 for(let j=1;j<=250000;j++){
  const a=p/(j*j*(j+1));S+=a;if(e<1&&a<1e-18)break;p*=e;
 }
 return 2*S/zeta2;
}
// Independent integration of Shannon's original shear length, with radial section breakpoints.
function integrate(s,N){
 let I=0;
 const a0=1/(2*s);
 const cut=1/(s+Math.sqrt(s*s-1)); // smaller root of a²−2sa+1=0
 for(const [A,B] of [[0,a0],[a0,cut],[cut,1/s]])for(let j=0;j<N&&B>A;j++){
  const a=A+(j+.5)*(B-A)/N,c=1-s*a,l=Math.min(a,c/s),u=Math.min(a,c/(s-a));
  const x=l+(1-s/a)*(u-l)+(c/a)*Math.log(u/l);
  I+=(B-A)*x/N;
 }
 return 4*I/zeta2;
}
function factorial(n){let f=1n;for(let k=2;k<=n;k++)f*=BigInt(k);return f;}
let algebra=0;
for(let k=1;k<=128;k++){
 const n=BigInt(k), f=factorial(k);
 if(f*f*(n+1n)**2n*(n+2n)!==n*(n+1n)*factorial(k-1)*factorial(k+2))throw Error("Catalan-beta simplification");
 algebra++;
}
const checks=[1,1.01,1.1,1.25,1.5,2,3,5,8,16].map(s=>{
 const e=1/(s*s),p=series(e),q=integrate(s,24000);
 if(!Number.isFinite(q)||Math.abs(p-q)>2e-8)throw Error([s,p,q]);
 return {s,p,q,TV:1-e/(zeta2*p)};
});
({algebra,checks});
```
