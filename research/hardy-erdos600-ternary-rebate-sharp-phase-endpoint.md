# Exact lower endpoint for the ternary retirement correction

In [Shannon's sparse ternary host](https://github.com/eliottcassidy2000/math/blob/7273505cb4246624f4792ef5f5cf0c2087639d4c/research/shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md), the exact optimum at the first legal retirement size is G_d=d 2^(d−1)+Σ_{i<2^d}s₃(i), for d≥6. This note pins down the previously unspecified minimum of its continuous correction. The accumulation interval of G_d/2^d−(1/2+log₃2)d is exactly

    [−log₃(3/2), 0].

The minimum comes from the unique significand u=3/2. It is approached along the irrational rotation; no integer d≥6 attains the lower endpoint. This is a sharp constant for the stated sparse host, not a result on unrestricted Erdős #600.

## First ternary departure from the middle

Use Shannon's notation
```
D(u)=1−log₃u−T(u)/u,
T(u)=Σ_{h≥0}3^(−h) ψ(3^(h−1)u),
ψ({x})=min(3{x},1,3(1−{x})),  1≤u≤3.
```
At u=3/2 every ψ is 1, so T=3/2 and D=−log₃(3/2). Let δ=|u−3/2|>0. Choose the least h≥0 for which z=3^(h−1)δ≥1/6. Such z is in [1/6,1/2], including the possible endpoint z=1/2 at h=0. Before this index all arguments remain on the plateau. At this index the deficiency 1−ψ is 3z−1/2, since the starting argument at u=3/2 is always a half-integer. If z≤5/18, at the next index the distance to the nearest half-integer is 1−3z, and the next deficiency is 5/2−9z. Hence the weighted total from these two positions is exactly 3^(−h)/3, which is at least (2/5)δ. If z≥5/18 then the current position alone supplies at least (2/5)δ, since 3^(−h)(3z−1/2)=δ(1−1/(6z)). The full upper envelope is therefore T(u)≤3/2−(2/5)δ.

To compare to a log correction set g(u)=u(1−log₃(u/(3/2))). It is strictly concave. Its two chords from u=3/2 to 1 and 3 give g(u)≥3/2−cδ with the same slope magnitude c=2log₃2−1<2/5 (equivalently 2^10<3^7). Consequently

    D(u)+log₃(3/2) = (g(u)−T(u))/u ≥ (2/5−c) |u−3/2|/u.

This is strict away from the stated minimizer. The upper endpoint D=0 is Shannon's entropy bound and the exact value at u=1. Continuity and equidistribution fill the entire accumulation interval. No actual u=2^d/3^A equals 3/2 by unique prime factorization. The same first departure argument also bounds 3/2−T(u) above by 3δ, since the geometric tail starts at h and 3^(−h)≤2δ. Thus the phase penalty grows linearly on both sides near the minimum: smoothing the middle ternary address to a quadratic minimum would miss the governing scale.

This is the digit analogue of keeping the first boundary hit in a [Ferrers wrap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-ferrers-weighted-wrap-log-phase-survives.md): the first scale leaving a constraint and its next scale carry the proof. It does not transfer the bound to prime-gap dynamics.

## Numerical replay of the digit expression

```js
const psi=x=>{const v=x-Math.floor(x);return Math.min(3*v,1,3*(1-v));};
const f=n=>{let z=0;for(let s=1;s<=n;s*=3){
 const q=Math.floor(n/(3*s)),v=n%(3*s),a=Math.floor(v/s);
 z+=3*s*q+s*a*(a-1)/2+a*(v%s);
}return z;};
const usingSeries=(u,k)=>{
 let T=0;
 for(let h=0;h<=k;h++)T+=3**(-h)*psi(3**(h-1)*u);
 return [1-Math.log(u)/Math.log(3)-T/u,T];
};
const lb=-Math.log(1.5)/Math.log(3), c=2*Math.log(2)/Math.log(3)-1;
let count=0;
for(let k=1;k<=9;k++){
 const B=3**k;
 for(let n=B;n<3*B;n++){
  const u=n/B,[D,T]=usingSeries(u,k),v=f(n)/n-Math.log(n)/Math.log(3);
  if(Math.abs(D-v)>1e-10||D<lb+(0.4-c)*Math.abs(u-1.5)/u-1e-10||D>1e-10)
    throw Error('phase check');
  count++;
 }
}
if(count!==59046||Math.abs(usingSeries(1.5,34)[0]-lb)>1e-13)throw Error('grid');

```
