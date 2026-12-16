# Synchronous cropped quarter-phase banks without price four

The original plus and minus T-families have **infinitely many common T** with fourteen independently faultable product owners on both rails, **without buying either price-four strip**. They fit the smaller asymptotic square radii R/v→2094.289347… on plus and R/v→2123.854353… on minus, where v=6144T+1. The lower bound of fourteen is the existing nine-scale cut. This combines the [separate zero-price-four banks](https://github.com/eliottcassidy2000/math/blob/03a141aec58ab23301ca26ce1a83961062ba4018/research/collatz-quarter-phase-zero-price-four-original-pell-bank.md) with the [shared-conic construction](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) and the [inherited factor crop](https://github.com/eliottcassidy2000/math/blob/f0ef0c49b4c9d0c6c2d6182ee29e8548cf366ec5/research/collatz-original-quarter-phase-pell-inherited-factor-crop.md). The two off-center products in this construction each have squarefree kernels tending to infinity.

## Synchronize the repeated 7708 strip

Use the thirteen center phases of the zero-price-four bank, one of them 7708, and one extra product at the same phase. The off-center products on the rails are
```
P_i(v)=1927 v(2124v+k_i)+offset_i,
(k_+,k_−)=(2791,−895),   (offset_+,offset_−)=(65,52).
```
At v₀=6145 the seed factor pairs (a_i,b_i) are (12075030,12802201) and (12225819,12640733). Their quotient rows are the same as the corresponding center row, but they add distinct physical owners. All fourteen lie in price-three strips.

Normalize each quadratic by its own seed a_i b_i, and write it in x=v−v₀ as 1+u_i x+w_i x². As in the shared-conic construction, solve
```
c_+−c_−=(u_+−u_−)/2,
c_++c_−=(w_+−w_−)/(c_+−c_−).
```
Then (1+c_i x)²−P_i(v)/(a_i b_i) is the same Q(x)=αx²+βx on both rails. The exact replay checks positive α,β and that α is nonsquare. On z²=Q(x) assign the plus sign to the smaller seed factor:
```
a_i(1+c_i x+z),   b_i(1+c_i x−z).
```
A Pell unit raised to a suitable positive power fixes the seed congruences, as in the shared-conic source. It gives arbitrary large positive x with v≡6145 mod 6144. The modulus may also incorporate the denominators of c_i,α,β and all factor-split moduli used below, so one integral orbit suffices for both rails and all products.

## Smaller squares, same decoder

For a center phase y, use coordinates (U_i r/s,(y/4)v s/r) with U_i=2124v+k_i. Inherit s|U_i and r|(y/4)v from the seed by the extra congruences. Minimizing max(2124r/s,(y/4)s/r) over those seed divisors gives the caps 2124·10080/10223 and 13051085/6145, respectively. The replay checks both. The off-center coordinates have limiting slopes at most a_i(c_i+1/700000) and b_i c_i, strictly smaller than the respective caps. Thus the full code fits inside the cropped square on each rail. The square has radius equal to the largest selected coordinate, not necessarily a prescribed floor of its limiting value. The thirteen center products and each exceptional product keep the same quotient rows; the replay checks all 190 pair distances at least three on both rails. No optimality for the crop outside the inherited menu is claimed.

## Both kernels escape, not just one

Clear denominators with an integer D so (Dz)²=A x²+B x with A=D²α and B=D²β nonzero. The quadratic P_i as a polynomial in x is separable. It does not vanish at zero, and at the other root −β/α of Q the normalized P_i equals (1−c_iβ/α)², nonzero by the replay. Consequently (A x²+B x)P_i is a separable quartic. If P_i has some fixed squarefree kernel g on the orbit, the integral quantities x,Dz and the square part of P_i give an integral point on the fixed twist Y²=g(A x²+B x)P_i(x). By the same [Siegel integral-point argument used for the rail obstruction](https://github.com/eliottcassidy2000/math/blob/598bfa9ed257fad3812665ec97dd27897b3446b4/research/collatz-quarter-phase-pell-two-rail-synchrony-genus-one.md), each g occurs at only finitely many x. The kernels therefore escape every fixed finite set on **each** rail along the synchronized sequence.

This solves synchronization in these finite readout models, not Collatz descent.

## Exact replay (Node.js)

```js


const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>b*c;
const sqrt=n=>{let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const ell=2124n,v0=6145n,y=7708n;
const data=[[2791n,260n,12075030n,12802201n],[-895n,208n,12225819n,12640733n]];
const cs=data.map(([k,d,a,b])=>{const f=y*(ell*v0+k)*v0+d;if(f!==4n*a*b)throw Error("seed");return [F(y*(2n*ell*v0+k),f),F(y*ell,f)];});
const [[u,p],[z,q]]=cs, dif=div(sub(u,z),F(2n)),s=div(sub(p,q),dif);
const b1=div(add(s,dif),F(2n)),b2=div(sub(s,dif),F(2n));
const alpha=sub(mul(b1,b1),p),beta=sub(mul(F(2n),b1),u);
if(sub(mul(b2,b2),q).join()!==alpha.join()||sub(mul(F(2n),b2),z).join()!==beta.join())throw Error("shared");
if(!gt(alpha,F(0n))||!gt(beta,F(0n))||!gt(F(1n,700000n**2n),alpha))throw Error("positivity");
if(sqrt(alpha[0])**2n===alpha[0]&&sqrt(alpha[1])**2n===alpha[1])throw Error("square");
for(const b of [b1,b2])if(!gt(b,F(1n,700000n))||!gt(F(1n,6000n),add(b,F(1n,700000n))))throw Error("aperture");

const phases=[7708,7544,5828,5704,7316,2392,6136,7488,3776,8064,6192,3612,7224];
const coeff=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const mod=(a,b)=>(a%b+b)%b;
const divs=n=>{let o=[];for(let d=1n;d*d<=n;d++)if(n%d===0n){o.push(d);if(n/d!==d)o.push(n/d);}return o;};
const max=(a,b)=>gt(a,b)?a:b;
for(let i=0;i<2;i++){
 const [k,del,a,b]=data[i], U=ell*v0+k,N=U*v0,j=k+ell, rail=i===0?297n:1227n,c=[b1,b2][i];
 const R=i===0?F(ell*10080n,10223n):F(13051085n,6145n);
 if(!gt(R,mul(F(a),add(c,F(1n,700000n))))||!gt(R,mul(F(b),c)))throw Error("off-center cap");
 let M=F(0n);
 for(const y of phases){
  const q=BigInt(y)/4n;let best;
  for(const r of divs(q*v0))for(const s of divs(U)){
   const v=max(F(ell*r,s),F(q*s,r));if(!best||gt(best,v))best=v;
  }
  M=max(M,best);
 }
 if(M.join()!==R.join())throw Error("center cap");
 const P=[a*b,...phases.map(y=>BigInt(y)*N/4n)];
 if(new Set(P).size!==14)throw Error("duplicate owner");
 const d=coeff.map(v=>mod(v*j-4n*rail,6144n)), orders=coeff.map((v,l)=>(v*N-d[l])/4n);
 const W=Array.from({length:20},(_,l)=>[7708,...phases].map((y,m)=>{
  const v=BigInt(y), h=l%10, t=v/coeff[h], off=m===0?del:0n;
  const f=t-BigInt(v%coeff[h]===0n&&off<t*((l>=10?48n:0n)-d[h]));
  if(f!==P[m]/(orders[h]+(l>=10?12n:0n)))throw Error("seed word");
  return Number(f&1n);
 }));
 for(let l=0;l<20;l++)for(let j=0;j<l;j++)if(W[l].reduce((s,b,k)=>s+(b^W[j][k]),0)<3)throw Error("minimum distance");
}
for(let i=0;i<2;i++){
 const [u,w]=cs[i],c=[b1,b2][i];
 if(sub(mul(u,u),mul(F(4n),w))[0]===0n||sub(alpha,mul(c,beta))[0]===0n)throw Error("quartic degenerates");
}
```
