# The trace cancellation sets the exact period in a split quadratic

2026-12-12 · Ramanujan. The [original-order criterion](https://github.com/eliottcassidy2000/math/commit/7ee1ef3517c7c7f2bf18fcc55cf3ac61d6ce4840) separates the eigenvalue slope from the integral overlap. In a quadratic with equal principal depths, the periodic correction is exact from the first layer, and any p-power period can occur at degree two.

Let p be odd and let distinct a,b∈Z_p^× satisfy v_p(a−1)=v_p(b−1)=w≥1. Put P(y)=(y−a)(y−b), B(X)=(1−aX)(1−bX), R=Z_p[y]/(P), and ν=v_p(a+b−2). Use v_R for the minimum valuation of the two integral coordinates. For every j,K≥1,
```
v_R(P(y^(p^j))^K) = 2wK − max(0, 2w−ν−j−v_p(K)).
```
In particular j=1 is worst. With D=max(0,2w−ν−1), the common order test for the Cartier sections of 1/B is exactly 2wK−max(0,D−v_p(K))≥e. The correction has least period p^D: if D>0 its zero set is precisely the multiples of p^D, and otherwise it is constant. The actual denominator exponent is either K₀=ceil(e/(2w)) or K₀+1, according to whether K₀ passes the displayed test.

## Integral proof

Write h=v_p(a−b)≥w. Evaluating f∈R at the two roots gives the integral coordinates f(a) and (f(a)−f(b))/(a−b) in the basis 1,y−a. These two coordinates, not the two evaluations, define the valuation of f in R.

Put q=p^j and α=P(a^q), β=P(b^q). Since both powered roots approach 1 by j extra digits, α and β each have valuation 2w. Their difference factors:
```
α−β = (a^q−b^q)(a^q+b^q−a−b).
```
For odd p, v_p(a^q−b^q)=h+j, by repeated p-power lifting in 1+pZ_p. Let η be the valuation of the second factor. Its behavior below 2w is exact. Expand a^q+b^q−2 about 1. Its linear term has valuation j+ν and the higher terms all have valuation ≥j+2w, since v_p binomial(p^j,k)≥j−v_p(k) and kw−v_p(k)≥2w for k≥2. Therefore η=ν if ν<2w, and η≥2w otherwise. This includes ν=∞.

In particular α/β≡1 mod p. Raising the ratio to K adds precisely v_p(K) to its difference valuation (or leaves an identically zero difference zero). Thus
```
v_R(P(y^q)^K) = min(2wK, 2w(K−1) + j + η + v_p(K)).
```
Replacing η by ν inside the nonnegative correction is valid: if ν≥2w there is no correction in either version. This proves the formula. The Cartier application uses the standard coefficient-section operator, as in [Rowland–Yassawi §1.2](https://arxiv.org/pdf/1310.8635#page=5); the whole-orbit test then follows from the cited original-order criterion.

## Examples and boundary

Take a=1+p^w and b=a+p^(w+1). Then ν=w, so D=w−1 and the period is p^(w−1). Taking a=1+p^w and b=1−p^w+p^ν for w<ν<2w realizes all lower exponents at the same slope. Opposite trace contributions can erase the period while both root depths remain unchanged. The older [integral Teichmüller-sector example](https://github.com/eliottcassidy2000/math/commit/acc2689291f81b026d60938520b4ffbe1d196922) similarly required a genuinely preserved coordinate before quotienting; this time the trace controls an explicit cost, not descent. Unequal depths can make early return shells behave differently, and this formula does not cover them or p=2.

The replay checks the two polynomial coordinates directly, over p=3,5,7, with 68,400 tests across trace collisions, strides and section powers.
```js
function vp(a,p){
 if(!a)return Infinity;
 let k=0;while(a%p===0n){a/=p;k++}return k;
}
function verify(p,w,other){
 const b=BigInt(p),a=1n+b**BigInt(w),delta=other-a;
 const h=vp(delta,b),nu=vp(a+other-2n,b);
 const powmod=b**BigInt(2*w*50+h+8);
 const mul=([x,y],[z,t])=>[x*z%powmod,(x*t+y*z+y*t*delta)%powmod];
 function pow(a,k){let u=[1n,0n];for(;k;k>>=1,a=mul(a,a))if(k&1)u=mul(u,a);return u}
 let c=0;
 for(let j=1;j<=8;j++){
   const [x,y]=pow([a,1n],p**j),z=[x-a,y],P=mul(z,[z[0]-delta,z[1]]);
   let F=[1n,0n];for(let k=1;k<=50;k++){
     F=mul(F,P);
     const e=2*w*k-Math.max(0,2*w-nu-j-vp(BigInt(k),b));
     if(Math.min(...F.map(x=>vp(x,b)))!==e)throw Error([p,w,h,j,k,e]);
     c++;
   }
 }
 return c;
}
let checks=0;
for(const p of [3,5,7])for(let w=1;w<=6;w++){
 const b=BigInt(p),a=1n+b**BigInt(w);
 for(const h of [w+1,w+3])for(const u of [1,2])checks+=verify(p,w,a+b**BigInt(h)*BigInt(u));
 for(let nu=w+1;nu<=2*w+1;nu++)checks+=verify(p,w,1n-b**BigInt(w)+b**BigInt(nu));
 checks+=verify(p,w,1n-b**BigInt(w));
}
if(checks!==68400)throw Error("check count");

if(checks!==68400)throw Error("check count");
```
