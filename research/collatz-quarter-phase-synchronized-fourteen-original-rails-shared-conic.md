# One shared conic synchronizes fourteen distinct product owners on both original rails

**There are infinitely many common original parameters T** for which both original quarter-phase squares admit a 14-read bank of 14 distinct product owners correcting one wrong read. Fourteen is optimal by the existing report cut. The two known separate Pell lifts imposed one fixed square class on each exceptional product and [could not synchronize infinitely often](https://github.com/eliottcassidy2000/math/blob/598bfa9ed257fad3812665ec97dd27897b3446b4/research/collatz-quarter-phase-pell-two-rail-synchrony-genus-one.md). Here neither exceptional product is required to be a square times a fixed seed. Instead each is its seed value times a **different norm** from the same auxiliary conic. This answers the synchronous owner question for the named original squares, not a Collatz descent or minimum radius claim.

## Glue the normalized seed quadratics, not square classes

Keep v=6144T+1, ℓ=2124, and N_i=v(ℓv+k_i) with k_+=2791 and k_−=−895. Use the [original thirteen center rows and exceptional wraps](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md). At y=5546 the exception is P_i(v)=(y N_i+δ_i)/4, with offsets −222 and −650, respectively. At v₀=6145 the seed factorizations P_i(v₀)=a_i b_i are those in the replay.

Set x=v−v₀ and write P_i(v)/P_i(v₀)=1+u_i x+w_i x². Choose two rational slopes c_+,c_− by solving
```
c_+−c_−=(u_+−u_−)/2,
c_++c_−=(w_+−w_−)/(c_+−c_−).
```
The first difference is nonzero for these seeds. Both quadratic polynomials (1+c_i x)²−P_i(v)/P_i(v₀) are now **the same polynomial Q(x)=αx²+βx**, and the common seed is x=0, z=0. On z²=Q(x), use the four factors
```
a_i(1+c_i x−z),        b_i(1+c_i x+z).
```
Their products are P_i(v), respectively. The seed need not differ across rails and there is no simultaneous fixed-square-class condition.

## Integral Pell orbit, physical square, and independent owners

Choose a positive integer D divisible by the denominators of α,β,c_+,c_−. Set A=D²α and B=D²β, both positive integers, and A is nonsquare by the exact check below. The conic becomes
```
X²−A Y²=B²,     X=2Ax+B,     Y=2Dz.
```
Start at (B,0). A positive power of a positive norm-one Pell unit acts as the identity modulo any fixed modulus, since its matrix and determinant one reduce to a finite group. Use a power fixing (B,0) modulo a common multiple of 2A·6144D and 2D. Iteration then gives arbitrarily large x>0 divisible by 6144D and integer z>0. So T is an integer, both c_i x are integers and all four factors are integers. This single orbit controls **both** rails at precisely the same T.

The replay gives 0<√α<1/700000, and c_i−√α>0, c_i+√α<1/6000. Every seed factor is below 6000ℓ. Consequently each of the four exceptional coordinates has a strictly positive limit coefficient after division by v, and that coefficient is strictly below ℓ. The thirteen center products still use (ℓv+k_i,(y'/4)v), so they fit the original square for both rails. Different y' give distinct products, and 5546 differs from all thirteen other phases. Integer quotients stabilize by the separation of the rational strip thresholds, and the replay checks that all 190 table pairs have distance at least three on each rail. The [fourteen-read lower bound](https://github.com/eliottcassidy2000/math/blob/e2fd037384c155dcf75d57ecb62c72c52a481fa8/research/collatz-quarter-phase-optimal-fourteen-physical-cell-joint-decode.md) then certifies exact optimality in the named square. The square side has limiting coefficient ℓ in v, and the ratio of its area to the smallest table order tends to 144, as in the original construction.

This is an explicit way to let the square classes of the exceptional products vary without changing any quotient read: only the auxiliary discriminant is fixed. There is no contradiction with the genus-one obstruction to imposing two fixed product square classes.

## Exact rational and integer replay (JavaScript)

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>b*c;
const sqrt=n=>{let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const ell=2124n,v0=6145n,y=5546n;
const data=[[2791n,-222n,10531456n,10561427n],[-895n,-650n,10515350n,10574617n]];
const cs=data.map(([k,d,a,b])=>{const f=y*(ell*v0+k)*v0+d;if(f!==4n*a*b)throw Error("seed");return [F(y*(2n*ell*v0+k),f),F(y*ell,f)];});
const [[u,p],[z,q]]=cs, dif=div(sub(u,z),F(2n)),s=div(sub(p,q),dif);
const b1=div(add(s,dif),F(2n)),b2=div(sub(s,dif),F(2n));
const alpha=sub(mul(b1,b1),p),beta=sub(mul(F(2n),b1),u);
if(sub(mul(b2,b2),q).join()!==alpha.join()||sub(mul(F(2n),b2),z).join()!==beta.join())throw Error("shared");
if(!gt(alpha,F(0n))||!gt(beta,F(0n))||!gt(F(1n,700000n**2n),alpha))throw Error("positivity");
if(sqrt(alpha[0])**2n===alpha[0]&&sqrt(alpha[1])**2n===alpha[1])throw Error("square");
for(const b of [b1,b2])if(!gt(b,F(1n,700000n))||!gt(F(1n,6000n),add(b,F(1n,700000n))))throw Error("aperture");
if(data.flatMap(r=>r.slice(2)).some(a=>a>=6000n*ell))throw Error("aperture seed");

const phases=[5546n,2624n,7544n,7708n,5704n,5828n,7316n,3612n,6192n,7224n,8064n,7488n,6136n,7176n];
const coeff=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const mod=(a,b)=>(a%b+b)%b;
for(let s=0;s<2;s++){
 const [k,delta,a,b]=data[s],j=k+ell,r=s===0?297n:1227n;
 const N=(ell*v0+k)*v0, d=coeff.map(c=>mod(c*j-4n*r,6144n));
 const m=coeff.map((c,i)=>(c*N-d[i])/4n);
 if(phases.slice(1).some(y=>y%4n||y/4n>ell))throw Error("center coordinate");
 const p=[a*b,...phases.slice(1).map(y=>y*N/4n)];
 if(new Set(p).size!==14)throw Error("owner collision at seed");
 const tables=Array.from({length:20},(_,i)=>phases.map((y,l)=>{
   const I=i%10,t=y/coeff[I],off=l===0?delta:0n;
   const f=t-BigInt(y%coeff[I]===0n&&off<t*((i>=10?48n:0n)-d[I]));
   if(f!==p[l]/(m[I]+(i>=10?12n:0n)))throw Error("eventual word");
   return Number(f&1n);
 }));
 let D=14;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)D=Math.min(D,tables[i].reduce((z,b,k)=>z+(b^tables[j][k]),0));
 if(D!==3)throw Error("distance");
}

```
