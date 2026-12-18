# Span-150 strict pair: order and the two-window interloper correlation

The [shortest strict admissible cubic-moment pair](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md) has half-offsets
```
A = (0,1,25,36,124,142,145,150), apex 3
B = (0,1,22,40,121,144,145,150), apex 1.
```
Put their starts at the [minimum wheel-compatible separation](https://github.com/eliottcassidy2000/math/blob/8593dbc7bf4abbc1d96d219020652bdb835e6256/research/weil-gilbreath-span-150-joint-prime-wheel-and-density.md), namely 420 ordinary units (210 half-units). Test extra sites inside the two windows only, not in the interval between the windows. Following [the span-65 first-order calculation](https://github.com/eliottcassidy2000/math/blob/55fbb25be5d38aef01c3ad305ca3a0e833167be0/research/heraclitus-gilbreath-span65-consecutive-interloper-penalty.md), condition on all 16 marks being prime; here we take one extra site in *each* window and compare with the product of the two separate one-window rates.

| Order | Individual sites left/right | Allowed cross pairs | Joint coefficient divided by product of marginals |
|---|---:|---:|---:|
| A then B | 62 / 62 | 3800 of 3844 | (0.998284, 0.998295) |
| B then A | 62 / 62 | 3844 of 3844 | (0.998608, 0.998619) |

The counts and ratios are statements about wheels and Euler products. Under fixed-tuple Hardy–Littlewood, they imply **negative leading conditional covariance in both orders**, even in the order where all cross-window pairs are admissible. The coefficient for spoiling both windows is about **1.006935931** times larger in B-first order, conditional on that order's 16 marks. Separately, the marked-only singular-series ratio S(A-first)/S(B-first) is exactly **23755427220592197/55681720895897600** (about 0.4266). Do not multiply or read these as observed prime frequencies without the stated hypothesis.

## Why merely counting possible extra sites fails

A-first leaves exactly two mod-13 omissions, 5 and 8 in half-units. Of the individually allowed sites, their counts in these residue classes are (6,4) on the left and (5,4) on the right. A forbidden pair fills both omissions: 6·4+4·5=44, and no other prime excludes a cross pair. With B first every cross pair passes. The [maximum simultaneous pools](https://github.com/eliottcassidy2000/math/blob/bb05ae9f41258265d7a04e962690b0495d4a12b8/research/gilbreath-span150-interloper-maximum-48-and-coherent-pools.md) and the [within-window factorial moments](https://github.com/eliottcassidy2000/math/blob/3aba90b99ba1920995dbbce242fbef506721e617/research/littlewood-gilbreath-span150-conditioned-interloper-correlations.md) observe different restrictions. This calculation retains cross-window pair weights rather than taking their Cartesian support or looking only within a window.

## Euler factors and conditional interpretation

For an order, let D be the 16 doubled marks. The constants L,R are sums of S(D∪{x})/S(D) over left and right sites. The constant J sums S(D∪{x,y})/S(D) over one extra site in each window. Under Hardy–Littlewood the respective conditional spoilage probabilities are asymptotic to L/log X and R/log X, and the probability of both is asymptotic to J/(log X)^2: repeated counting in the both-event requires at least three distinct extra primes and is of smaller order. This does not require a two-term expansion of the marked-only count. The sign of the leading conditional covariance is the sign of J−LR.

Compute the finite factors using half-unit residues for odd primes through 360; the factor at 2 is 2 per added site. At larger odd primes there are no residue collisions. The shared tail of J/(LR) is therefore T=Π_{p>360}(1−1/(p−17)^2). Summing all integers after 100000 gives a tail error at most 1/(100000−17); the directed fixed-point rounding below encloses the finite product. The remaining primes supply the same factor to J for both orders, so the cross-order J quotient is exact rational without a tail approximation. This treats the order switch as a marked change, just as the earlier [separate-versus-coherent wheel charts](https://github.com/eliottcassidy2000/abstract-structures/blob/d4de8d4a4e1337a8567e3efbdd85147fb9c171e1/abstract-concepts/gilbreath-ideal-moments-joint-wheel-vs-density.md) retain the common registration.

## Exact replay

```js
const A=[0,1,25,36,124,142,145,150],B=[0,1,22,40,121,144,145,150];
const cutoff=360,H=150,d=210, primes=[];
for(let p=3;p<=cutoff;p+=2)if(primes.every(q=>p%q))primes.push(p);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const f=(a,b=1n)=>{if(a===0n)return [0n,1n];const d=gcd(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>f(a*c,b*d);
const div=([a,b],[c,d])=>f(a*d,b*c);
const val=([a,b])=>Number(a*1000000000n/b)/1e9;
function run(L,R){
 const Z=[...L,...R.map(t=>t+d)], masks=primes.map(p=>new Set(Z.map(x=>x%p)));
 function weight(X){
 let a=1n,b=1n;
 for(let i=0;i<primes.length;i++){
  const p=primes[i],S=masks[i],m=X.length,D=new Set(X.map(x=>x%p).filter(r=>!S.has(r))).size;
  const u=p-S.size,v=u-D;if(v<=0)return [0n,1n];
  a*=BigInt(v)*BigInt(p)**BigInt(m);b*=BigInt(u)*BigInt(p-1)**BigInt(m);
 }
 return f(a*2n**BigInt(X.length),b);
 }
 const E=Array.from({length:H-1},(_,i)=>i+1), left=E.filter(x=>!L.includes(x)).map(x=>[x,weight([x])]).filter(t=>t[1][0]),right=E.filter(x=>!R.includes(x)).map(x=>[d+x,weight([d+x])]).filter(t=>t[1][0]);
 const sums=L=>L.reduce((s,x)=>add(s,x[1]),[0n,1n]);
 let both=[0n,1n],nonzero=0;
 const blocked=new Map();
 for(const [x,u] of left)for(const [y,v] of right){const w=weight([x,y]);if(w[0])nonzero++;both=add(both,w);if(!w[0])for(let i=0;i<primes.length;i++){const p=primes[i];if(new Set([...masks[i],x%p,y%p]).size===p)blocked.set(p,(blocked.get(p)||0)+1);}}
 const l=sums(left),r=sums(right),rho=div(both,mul(l,r));
 return {left:left.length,right:right.length,nonzero,l,r,both,rho,blocked,display:[val(l),val(r),val(both),val(rho)]};
}
const U=run(A,B),V=run(B,A);
function within([a,b],l,u){return l*b<a*10n**9n && a*10n**9n<u*b;}
if(U.left!==62||U.right!==62||V.left!==62||V.right!==62||U.nonzero!==3800||V.nonzero!==3844)throw Error("counts");
if(String([...U.blocked])!=="13,44"||V.blocked.size)throw Error("blocking prime");
if(!within(div(V.both,U.both),1006935931n,1006935932n))throw Error("both ratio");
const N=100000, composite=new Uint8Array(N+1), S=10n**18n;
for(let p=2;p*p<=N;p++)if(!composite[p])for(let j=p*p;j<=N;j+=p)composite[j]=1;
let lo=S,hi=S;for(let p=361;p<=N;p++)if(!composite[p]){
 const e=BigInt(p-17)**2n;lo=lo*(e-1n)/e;hi=(hi*(e-1n)+e-1n)/e;
}
lo=lo*BigInt(N-18)/BigInt(N-17);
for(const [z,l,u] of [[U,998284000n,998295000n],[V,998608000n,998619000n]]){
 if(!within(mul(z.rho,[lo,S]),l,u)||!within(mul(z.rho,[hi,S]),l,u))throw Error("tail certificate");
}
function marks(L,R){return [...L,...R.map(t=>t+210)];}
const D=marks(A,B),E=marks(B,A);
let m=[1n,1n];for(const p of primes)m=mul(m,f(BigInt(p-new Set(D.map(x=>x%p)).size),BigInt(p-new Set(E.map(x=>x%p)).size)));
if(m.join("/")!=="23755427220592197/55681720895897600")throw Error("marked ratio");
```
