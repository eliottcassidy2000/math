# Antipodal Fermat boxes: exact projector denominators in every even degree

This combines [Littlewood's primitive box-plus-ruling basis](https://github.com/eliottcassidy2000/math/blob/beac657f37cb3d84a8ab548c0f675bb4ab2ad889/research/littlewood-fermat-phase-boxes-saturation-ruling-parity-dichotomy.md), [the matching-plane Gram kernel](https://github.com/eliottcassidy2000/math/blob/b51110f29cb6bcc99c559bd94741c2d1c8920a15/research/gauss-hodge-matching-plane-cube-gram-smith-all-dimensions.md), and the [sextic's three projector registers](https://github.com/eliottcassidy2000/math/blob/2bc20e28cc0c9dce71214ed40d134dd2bd51e681/research/heraclitus-hodge-ten-class-projector-three-denominators.md). Keep the antipodal two phases in every coordinate pair on complex Fermat of degree 2m≥6 and dimension 2k, k≥1. Let r=k+1. Write H=h^k, let L be all 2^r marked planes plus H, and let A be one ruling pullback under the m-th power map. Choose one of the two rulings as below. We compute the projection onto the extra line orthogonal to L, relative to its primitive integral generator t.

| Half-degree | Some marked plane pairing free | All plane pairings zero, H free | All old pairings zero |
|---|---:|---:|---:|
| m odd | Q | Q/2^k | Q/2^(k+1) |
| m even | Q | Q | Q/(m−1)^(k+1) |

Here Q=abs(t²). For odd m it is 2^(2k+1) m^k (m^(k+1)−1); for even m it is m^(2k+1)(m−1)^(k+1)((m−1)^(k+1)−1)/2. In particular the odd sextic example gives 7488, 1872, 936, while the even octic fourfold gives 359424, 359424, 13312. The extra line is absent at degree four, where the antipodal ruling is already in L.

## Orthogonal complement calculation

Put ε=(−1)^k and D=2A−m^k H. The map to the quadric has degree m^(2k+1), by comparing top powers of its hyperplane pullback. The quadric ruling difference has square 2ε, hence D²=2ε m^(2k+1). Its pairing with a marked plane is ε m^k times its ruling sign, and D·H=0. This uses degree m^k on a marked plane, and the familiar quadric ruling pairing: self plus cross equals 1, self minus cross equals ε.

The plane Gram, at Hamming distance j, is [1−(1−2m)^(r−j)]/(2m), with H·L_s=1 and H²=2m.

* If m is odd, the two phases in any pair map to opposite signs. Orient the signed sum S so D·L_s=ε m^k sign(s). The Walsh eigenvalue of the alternating sign vector is ε(2m)^k by the binomial theorem, and S·H=0. Thus t=2^k D−S=2^(k+1) A−2^k m^k H−S is orthogonal to L. Because its plane coefficients are ±1 it is primitive in the saturated box-plus-ruling basis. Taking its square gives ε Q.
* If m is even, every marked plane maps to the same ruling sign. Choose A on that side so D·L_s=ε m^k for all s, and let S be the unsigned sum of planes. Put S'=S−(2^k/m)H. The constant plane eigenvalue, after this hyperplane subtraction, is ε 2^k(m−1)^r/m. Consequently 2^k(m−1)^r D−m^r S' is orthogonal to L. Its primitive integral form is
```
t = (m−1)^r A − [m^k((m−1)^r−1)/2] H − (m/2)^r S.
```
Indeed the two coefficients at A and at the individual planes are coprime, so no further division is possible. Squaring with D·S'=ε 2^r m^k gives ε Q.

## Sharpness of the three registers

The saturated basis of [H, all marked planes, A] means all their ambient integral pairings can be prescribed independently (extend a functional on a primitive subgroup, then use unimodularity). If a coefficient vector t has entries c_A,c_H,c_s, the numerator subgroup of the projector on any pinning domain is the gcd of the free-slot coefficients, and the denominator is Q divided by that gcd. If any plane is free, its coefficient is coprime to c_A in either parity. With all planes pinned, the odd-case gcd(c_A,c_H) is 2^k; the even-case gcd is one because m and (m−1) are coprime and (m−1)^r is odd. Pinning H as well leaves just abs(c_A). These same A-coefficients give the exact gluing indices of L+Zt in the marked box-plus-ruling span.

The 40 exact Gram checks below are only a replay, not the all-degree proof. The scope is the complex Fermat construction, not an assertion of the extra class at the pinned endpoint or an integral cycle-image theorem in characteristic five.

```js
const pow=(x,y)=>BigInt(x)**BigInt(y);
const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b];}return a;};
function weight(u){let s=0;while(u){u&=u-1;s++;}return s;}
let tested=0;
for(let k=1;k<=5;k++)for(let m=3;m<=10;m++){
 const r=k+1,d=2*m,L=2**r,sign=BigInt((-1)**k),M=BigInt(m), bin=i=>m%2?BigInt((-1)**weight(i)):1n;
 const A=m%2?pow(2,k+1):pow(m-1,r), H=m%2?-pow(2,k)*pow(m,k):-pow(m,k)*(pow(m-1,r)-1n)/2n, C=m%2?1n:pow(m/2,r);
 const D=m%2?pow(2,2*k+1)*pow(m,k)*(pow(m,k+1)-1n):pow(m,2*k+1)*pow(m-1,r)*(pow(m-1,r)-1n)/2n;
 const v=[H,A,...Array.from({length:L},(_,i)=>-C*bin(i))];
 const form=(i,j)=>{
   if(i>j)[i,j]=[j,i];
   if(i===0)return j===0?BigInt(d):j===1?pow(m,r):1n;
   if(i===1)return j===1?(1n+sign)*pow(m,2*k+1)/2n:(1n+sign*bin(j-2))*pow(m,k)/2n;
   return (1n-pow(1-d,r-weight((i-2)^(j-2))))/BigInt(d);
 };
 const p=v.map((_,j)=>v.reduce((a,b,i)=>a+b*form(i,j),0n));
 if(p.some((q,j)=>j!==1&&q)||v.reduce((a,b,i)=>a+b*p[i],0n)!==sign*D)throw Error("Gram");
 if(g(A,C)!==1n||g(A,H)!==(m%2?pow(2,k):1n))throw Error("gcd");
 tested++;
}
if(tested!==40)throw Error("count");
```
