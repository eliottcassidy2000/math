# The first-lap interval rules out the worst sixteen-runner ellipsoid shapes

Refine the [sharp unrestricted ellipsoid shape bound](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/research/lonely-runner-sixteen-largest-speed-ellipsoid-flag-bound.md) using the [endpoint method](https://github.com/eliottcassidy2000/math/blob/666b0eda576d9637ae488bfb8972f3946222ffb3/research/lonely-runner-synchronized-endpoints-beat-shift-capacity.md). For fifteen distinct positive moving speeds, a primitive counterexample to radius 1/16 has
```
log(speed product) < 495.249
```
assuming the lower cases needed by Allikvere's flag theorem. In particular, the 92 consecutive primes 17 through 521 now suffice as a target (previously 93 through 523). This improves the product side; the required prime divisibilities are not established.

## Directly exclude the shape extremizers

Write M for the largest speed, u for the second largest divided by M, and l for the smallest divided by M. The fourteen smaller runners all stay safe on the closed first-lap interval
```
[1/(16 l M), 15/(16 u M)] .
```
Whenever this interval has length at least 2/(16M), it cannot fit in one open bad component for the last runner, so there is a lonely time. Thus a counterexample necessarily has
```
l < u/(15−2u).
```
In particular the unrestricted shape optimizer (all small speeds equal to M/14) is nowhere near being a counterexample. This direct exclusion needs no assumption on lower cases.

## Refined shape bound R<111/250

On the region where the zero-ambient-axis ellipsoid from the preceding note is valid and u≤3/5, write φ(v)=v^(1/15)/(1+v). The new inequality implies l<1/14, where φ is increasing, so the shape factor satisfies
```
R < 15 φ(1/14)^12 · F(u),
F(u)=u^(2/15)(15−2u)^(14/15)/((1+u)(15−u)).
```
In fact F=φ(u)φ(u/(15−2u)); the other twelve small coordinates each contribute at most their independent maximum φ(1/14). The derivative of log F has the sign of −28u³+392u²−3210u+450. This polynomial is strictly decreasing on [0,3/5] and its root is in (.142,.143). Substituting the interval endpoints in the monotone factors gives R<.444.

If u≤3/5 but the zero-axis ellipsoid is not valid, the third largest normalized speed is >1/4, since u+v+uv≤1 for u≤3/5 and v≤1/4. Also u>2/5, since otherwise every pair of nonmaximal speeds satisfies that inequality. Use the original ellipsoid weights q(v)=1+2v−v². Set a(v)=q(v)/v^(2/15), w(v)=v²/q(v). As in the first note, a is minimized at the small critical point (.08463,.08464) or at 1, and w is increasing. This gives
```
a(v)>807/500 for all v;
a(v)>43/25 on [1/4,1], >37/20 on [2/5,1], >49/25 on [3/5,1].
```
Combine these with w(1/4)=1/23, w(2/5)=4/41 and w(3/5)=9/46. In the invalid-ellipsoid case the original shape denominator squared H is at least
```
(1+2/23+8/41)(43/25)(37/20)(807/500)^12.
```
If u>3/5 instead, it is at least (1+18/46)(49/25)(807/500)^13. Both bounds exceed 225/(.444)². These regions exhaust the normalized shape space.

Use K=233570089/12695029890685690413859209216000000000000 from the [original flag calculation](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/research/lonely-runner-sixteen-largest-speed-ellipsoid-flag-bound.md). Then the exact squared product bound is K^(−15)(111/3750)^30. The forced divisor lcm(2,…,16)=720720 times the primes 17,…,509 (91 primes) is still below the bound. Including 521 (92 primes) exceeds it.

Exact rational checks:
```js
const mul=([a,b],[c,d])=>[a*c,b*d], pow=([a,b],e)=>[a**BigInt(e),b**BigInt(e)];
const lt=([a,b],[c,d])=>a*d<c*b;
const prod=A=>A.reduce(mul,[1n,1n]);
const q=(a,b)=>[b*b+2n*a*b-a*a,b*b];
function aBound(L,U,lo){return lt(mul(pow(lo,15),pow(U,2)),pow(q(...L),15));}
const amin=[807n,500n],target=[111n,250n];
if(!aBound([8463n,100000n],[8464n,100000n],amin))throw Error("global weight");
for(const [x,y] of [[[1n,4n],[43n,25n]],[[2n,5n],[37n,20n]],[[3n,5n],[49n,25n]]])
 if(!aBound(x,x,y))throw Error("endpoint weight");
const skew=prod([[14n**168n,15n**165n],pow([143n,1000n],2),pow([14716n,1000n],14),pow([1000000n,1142n*14857n],15)]);
if(!lt(skew,pow(target,15)))throw Error("skew");
const H1=prod([[32n,23n],[49n,25n],pow(amin,13)]);
const H2=prod([[41n*23n+8n*23n+2n*41n,41n*23n],[43n,25n],[37n,20n],pow(amin,12)]);
for(const H of [H1,H2])if(!lt([225n,1n],mul(H,pow(target,2))))throw Error("non-skew");
const bound=mul(pow([12695029890685690413859209216000000000000n,233570089n],15),pow([111n,3750n],30));
const isp=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1;};
let P=720720n,k=0;
for(let p=17;p<=521;p++)if(isp(p)){P*=BigInt(p);k++;if(lt(bound,[P*P,1n])!==(p===521))throw Error("gate threshold");}
if(k!==92)throw Error("gate count");
```

The [same-mark ellipsoid calculation](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/research/lonely-runner-sixteen-largest-speed-ellipsoid-flag-bound.md), [endpoint leaf rather than width alone](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md), and [micro/macro anisotropic mark](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7fb2e8f9134c314214eeb20be5c1c62e37bb5c9/research/erh-anisotropic-three-ledger-hexagonal-one-collision-vector.md) combine here in a useful direction: first remove geometrically impossible counterexample shapes instead of optimizing uniformly over the whole simplex.
