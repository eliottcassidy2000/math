# Fifteen slots suffice for an arbitrarily long fixed-moment tetrahedral interval

The [sparse digit ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) gives consecutive totals with logarithmically growing slot count. For repeated indices there is a different construction: two quadratic banks with centers a half-step apart repair the remainder after a cubic jump, using **15 slots independently of interval length**.

## Theorem

Write F(x)=(x³−x)/6, so F(x) is the tetrahedral number at index x−1. For each integer R≥1 put H=5R+5, B=16R²+3, and A=12F(H)+3F(H+1)+HB. Every integer in [A,A+R³−1] is a sum of 15 positive tetrahedral numbers, in one common fiber of the first and second index moments. In x-coordinates those moments are 15H+3 and 15H²+6H+3+2B. The same constancy holds in actual index coordinates x−1. The total index is O(R), the optimal order for an interval of length R³ with a fixed number of slots, since any sum at total positive index S is O(S³). Repeated indices are allowed.

## Proof

Use offsets from H. Take a cubic triple (2u,−u,−u), three integral-centered pairs (−v_i,v_i), and three half-integral-centered pairs (−w_i,1+w_i), all i=1,2,3. Put a=Σ w_i(w_i+1)/2 and b=Σ v_i². The offset first moment is 3. Against the zero-parameter baseline, the respective changes in squared-offset sums are 6u², 2b, 4a; the changes in cubed-offset sums are 6u³, 0, 6a. Thus the fixed moment condition is 3u²+b+2a=B, and expansion of F at H gives total A+u³+a. This is the role of the half-step: after cancellation of the common quadratic contribution HB it leaves coefficient **one**, not two, on the triangular bank.

For 0≤n<R³ choose the largest integer u with u³≤n and u+n odd. Then −1≤u≤R−1 and a=n−u³≥0. Set b=B−3u²−2a. For u≥0, a≤6u²+12u+7 since n<(u+2)³. Consequently 3u²+2a≤15u²+24u+14≤15R². For u=−1, n=0 and 3u²+2a=5. Therefore b>0. Modulo 4, b≡3−u²−2n, which equals 1 for odd n and 2 for even n. Gauss–Legendre represents b as three squares, and Gauss's triangular theorem represents a as three nonnegative triangular numbers (apply the same three-square theorem to 8a+3, whose representing squares must all be odd). See Gauss, [Disquisitiones Arithmeticae, Art. 291–293](https://www.math.uni-bielefeld.de/~sieben/Disquisitiones.ocr.pdf#page=175). Choose v_i,w_i nonnegative. Since b≤B and 2a≤B, all |v_i|,w_i≤√B, and H is large enough that all x≥2. This proves the theorem.

## Scope and next question

The integer/half-integer center separation is an exact two-rail mechanism, in the sense of the [Moore/Pollock branch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6f3e0aa24c17bd2e306a3388189b35630709ccff/abstract-concepts/pollock-moore-branch-height-address-and-marks.md), not an implication from existence of any Moore graph. The triangular correction fills a gap before the next eligible cube, and the square bank absorbs the moment cost; dropping either bank loses that proof. This gives neither five tetrahedra nor fifteen *distinct* indices. The old growing distinct ladder stays relevant.

## Exact replay (90,000 target and moment checks)

```js
const replay = ()=>{
 const Hmax=24;let checked=0;
 const F=x=>(x**3-x)/6;
 for(let R=1;R<=Hmax;R++){
 const B=16*R*R+3,H=5*R+5,N0=12*F(H)+3*F(H+1)+H*B;
 const three=map=>{const out=[];for(let i=0;map(i)<=B;i++)for(let j=i;map(i)+map(j)<=B;j++)for(let k=j;map(i)+map(j)+map(k)<=B;k++)out[map(i)+map(j)+map(k)]??=[i,j,k];return out};
 const sq=three(x=>x*x),tr=three(x=>x*(x+1)/2);
 for(let n=0;n<R**3;n++){
 let u=Math.floor(Math.cbrt(n));if((u+n)%2===0)u--;
 const a=n-u**3,b=B-3*u*u-2*a;
 const v=[H+2*u,H-u,H-u,...sq[b].flatMap(x=>[H-x,H+x]),...tr[a].flatMap(x=>[H-x,H+1+x])];
 const sum=f=>v.reduce((s,x)=>s+f(x),0);
 if(v.length!==15||Math.min(...v)<1||sum(x=>x)!==15*H+3||sum(x=>x*x)!==15*H*H+6*H+3+2*B||sum(F)!==N0+n)throw Error([R,n]);
 checked++;
 }
 }return checked;
};
console.log(replay());
```
