# The unit-deficit exceptional branch is the unique global optimum

The [existence of an exceptional lane](https://github.com/eliottcassidy2000/math/blob/78772f00fdaba47b0b48358fd169be968e58513e/research/gilbreath-finite-deficit-exceptional-lane.md) and [Euler's log-log refinement](https://github.com/eliottcassidy2000/math/blob/8625ce38c97df37122ca10f264b89fefb6b47980/research/euler-gilbreath-exceptional-lane-loglog.md) left open whether that local branch was global. It is: just below total deficit one the unique optimizer has one lane; at one it has one saturated lane; and just above one the unique optimizer up to lane permutation is the two-lane branch from those papers. The statement holds uniformly in bank size at least two.

## A checked strict inequality at unit total deficit

By the [finite reduction](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md) and c>1/2 for the inflection c, only one or two active lanes can occur for total deficit near one. At exactly one the needed inequality is
```
Δ(z)+Δ(1−z) < log 2       for 0<z≤1/2.
```
For z≤1/50, put u=√(2z−z²). The derivative formula and artanh(u)/u≤1+u²/[3(1−u²)] imply Δ'(z)≤6z. On the other side Δ'(1−z)≥2z[log(3/(2z))−1]>6z, using arcosh(1/z)≥log(3/(2z)). Thus the gap is strictly increasing from zero there.

For the remaining compact interval use the following integer certificate. At the 2401 endpoints of a grid of spacing 1/5000 on [1/50,1/2] it bounds the gap below by 0.000812656104737688. Throughout the interval 0≤Δ'≤2 follows from Δ'(z)=2 y/sinh y−2 cosh y/cosh(2y), so the gap changes by at most 2 times the distance to the nearest sample. It therefore stays strictly positive. All log computations below use only integer interval arithmetic: scale the argument into [1,2), apply 20 terms of 2 atanh to a ratio at most 1/3, and allow 20 truncation units plus one tail unit. The monotone product u log((1+u)/(1−u)) uses an enclosing upper square root.

```js
const S=10n**18n;
function isqrt(n){
  if(n===0n)return 0n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
}
function sumlog(n,d){
  const a=n-d,b=n+d,aa=a*a,bb=b*b;
  let v=a,w=b,z=0n;
  for(let k=0;k<20;k++){
    z+=(2n*S*v)/(BigInt(2*k+1)*w);v*=aa;w*=bb;
  }
  return [z,z+21n];
}
const L2=sumlog(2n,1n);
function logI(n,d){
  let e=0n;
  while(n<d){n*=2n;e--;}
  while(n>=2n*d){d*=2n;e++;}
  const [l,h]=sumlog(n,d);
  return e>=0n?[l+e*L2[0],h+e*L2[1]]:[l+e*L2[1],h+e*L2[0]];
}
function upper(z){
  const b=5000n-z;
  const u=isqrt((25000000n-b*b)*S*S/25000000n)+1n;
  const first=logI(b*b,50000000n-b*b)[1];
  const second=logI(S+u,S-u)[1];
  return first+(u*second+S-1n)/S;
}
let min=S;
for(let z=100n;z<=2500n;z++){
  const gap=L2[0]-upper(z)-upper(5000n-z);
  if(gap<min) min=gap;
}
if(min!==812656104737688n)throw Error(min.toString());
```

## From the strict unit inequality to global selection

For D approaching one, all maximizers, represented as sorted pairs with a possible zero, approach (1,0) by compactness and strictness. That compactness is independent of bank size because the finite reduction already limits the active count to two in a neighborhood of one.

Below one, a split at D=1−ε near (1,0) has a small lane x and large lane 1−(ε+x). Its gain derivative with respect to x is at most 6x−2(ε+x)[log(3/(2(ε+x)))−1]<0 near zero. Thus only x=0 is optimal. Above one, write D=1+ε and the split (1−v, ε+v). The derivative at v=0 is positive. In a fixed sufficiently small v-neighborhood, its second derivative is negative, because Δ''(1−v) tends to −∞ and Δ''(ε+v) is bounded. The local critical branch exists as shown in the earlier exceptional-lane paper and is unique there; by compactness it is the unique global maximizer. In particular the log-log displacement from Euler's derivation now describes the global branch in this neighborhood.

This is the bounded-total counterpart to [the finite cubic rounding switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). The argument combines a [named compact-boundary comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) with a tiny exact certificate; the failure of whole-lane saturation under a perturbation echoes [the matched-channel floor boundary](https://github.com/eliottcassidy2000/math/blob/9a5c58936e47e86b0b39523593e5fb628db465bd/research/hadamard-broadcast-noise-floor-matched-star-tv-local-envelope.md). This is a finite optimization of the Gaussian crossover coefficient, not a claim about prime data.
