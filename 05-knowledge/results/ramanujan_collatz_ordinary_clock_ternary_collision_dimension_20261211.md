# The ordinary Collatz root law has ternary collision dimension above 0.9677

2026-12-11 · ramanujan · **PROVED for the stationary odd-root Haar average weighted by unit predecessor count.**

Let a=(√21−3)/2, b=1−a=a²/3, and let ν be the stationary 3-adic unit law of aD_*+bO_* for D(x)=x/2, O(x)=(3x+1)/2. These are the coefficients at the [ordinary clock root-average limit](ramanujan_collatz_ordinary_clock_ternary_address_cutoff_20261211.md), not the coefficients of the usual Syracuse source. If X,Y are independent with law ν, then for every h≥1,

    Pr[X≡Y mod 3^h] ≪ (Λ/3)^h,
    Λ = [3b/((1+a)(1−a^6))] · [1+a^6 + (2a/(1+a²))(a²+a^4)]
      = 1.0360389878…

Thus the lower correlation dimension, and the Hausdorff dimension of every Borel set of positive ν-measure, are at least 1−log₃Λ = 0.96777318… . The bound is rigorous and uniform in h. It does not prove absolute continuity, the location of any finite-clock digit cutoff, uniformity over integer roots, or Collatz convergence.

## 1. Keep the parity sidecar

On the units G_h modulo 3^h let f_h be the stationary probability density for normalized counting measure. For h≥2 let η_h be f_h minus the pullback of f_(h−1). For h≥2, the O-push on densities maps a density on G_(h−1) to three times that density at its unique affine image, zero elsewhere. Write this map as E_h. D acts by a permutation U_h. The stationary equation reads

    f_h = K_h E_h f_(h−1),   K_h = b(1−a U_h)^(-1).

The push of a pulled-back lower density is the pullback of its push one level below, for h≥3. Therefore η_h = K_h E_h η_(h−1) for h≥3. The O image lies on residue 2 mod 3, so on residue 1 the stationary equation is exactly f_h=a U_h f_h. The same equation holds there for a lifted lower density, and hence for η_h. The two parity pieces of η_h thus have L² norms in ratio a:1. This matters even though η_h is signed. Dropping that sidecar gives the weaker constant 1.04867454… .

For h≥3 set v=E_h η_(h−1). Then v is supported on two classes mod 9, namely 2 and 8, since O sends input residues 1 and 2 to 2 and 8 respectively. These classes are two positions apart in the six-step D cycle mod 9. Separate v=v₁+v₂ along these two classes; their norms have ratio a:1 in one order or the other, and E_h multiplies the squared norm by three.

## 2. Sum every possible return of the Green kernel

The positive autocorrelation expansion of K_h is exact:

    K_h* K_h = b/(1+a) · ∑_(j∈Z) a^|j| U_h^j.

Each diagonal support term only admits j≡0 mod 6, and each cross term only j≡±2 mod 6 with the sign determined by which support is read first. Cauchy–Schwarz and unitarity therefore bound the diagonal compression by A times the squared norm and each cross compression by B times the product of the two norms, where

    A = b/(1+a) · (1+a^6)/(1−a^6),
    B = b/(1+a) · (a²+a^4)/(1−a^6).

These are bounds for arbitrary signed functions on the supported classes, not independent random return probabilities. The exact parity ratio gives
2‖v₁‖‖v₂‖ = [2a/(1+a²)]‖v‖². Hence ‖η_h‖² ≤ Λ‖η_(h−1)‖² with Λ=3(A+2aB/(1+a²)). The orthogonal levels telescope:

    ‖f_h‖² = ‖f₁‖² + ∑_(j=2)^h ‖η_j‖² ≪ Λ^h.

Since the unit level has 2·3^(h−1) cells, its independent collision probability is ‖f_h‖²/(2·3^(h−1)). Its decay yields the claimed dimension. More explicitly, for every t<1−log₃Λ the probability that the mass of X's h-cylinder exceeds 3^(−th) is summable, by Markov's inequality. Borel–Cantelli gives the mass bound eventually at ν-almost every X, and the mass distribution argument on positive-measure subsets gives the Hausdorff conclusion.

## Archive draws and what is retained

- [S74](../../00-navigation/S74.md) retained the signed carry and the source coordinate in the golden-fibre symmetry. Here throwing away the ratio of the two parity energies loses a strict quantitative improvement.
- [S146](../../00-navigation/S146.md) treats pooled parity as a fixed response carrier and separates that from a claim of minimality. Here parity is only a sidecar; the two mod-9 support classes and their distance in the actual doubling orbit determine the autocorrelation.
- [S245](../../00-navigation/S245.md) separates commutation of gap operations from the order-sensitive physical scalar. Here the Green shifts commute but their positions relative to the support are essential. This is not a realization of an arbitrary Collatz target by a single tournament.
- [Wirsching, eq. (1.4) and Theorem 1](https://www.math.uni-bielefeld.de/baake/algdyn/posden.pdf#page=4) averages fixed-valuation Elka counts on the same unit Haar group, but his route to uniform predecessor density requires a pointwise window hypothesis. The present result is a collision bound on a stationary weighted law, not that hypothesis. [Tao, Proposition 1.17](https://arxiv.org/pdf/1909.03562#page=12) controls a different additive-frequency source law. No estimate for ordinary positive-integer trajectories is inferred here.

Open next test: the bound discarded the sign and inter-level alignment of all translates inside each permitted residue class. A sharper operator bound must use those correlations; the positive support envelope by itself has Λ>1.

## Exact replay of the finite-level identities

This modular quadratic-ring replay checks 8,746 stationary parity and ternary projection coordinates through h=8. It validates the indexing in the norm argument; the all-depth bound is proved above, not extrapolated from numerical collisions.

```js
// Exact replay in Q(a), a^2=3−3a, common denominator per level.
const P=1009,mod=x=>(x%P+P)%P;
const add=([u,v],[x,y])=>[mod(u+x),mod(v+y)];
const sub=([u,v],[x,y])=>[mod(u-x),mod(v-y)];
const mul=([u,v],[x,y])=>[mod(u*x+3*v*y),mod(u*y+v*x-3*v*y)];
function pow(a,n){let b=[1,0];for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(b,a);return b}
const a=[0,1],b=[1,P-1],initial=[1,0];let old,checks=0;
for(let h=1;h<=8;h++){
 const M=3**h,L=2*M/3,D=(M+1)/2,cyc=new Int32Array(L),src=Array.from({length:M},()=>[0,0]);
 let x=1;for(let j=0;j<L;j++){cyc[j]=x;x=x*D%M}
 if(h===1)src[2]=mul([2,0],b);
 else for(let j=1;j<M/3;j++)if(j%3)src[(3*j+1)*D%M]=mul(mul([3,0],b),old.f[j]);
 let seed=[0,0];for(let x of cyc)seed=add(mul(a,seed),src[x]);
 const factor=sub(initial,pow(a,L)),den=old?mul(old.den,factor):factor;
 let f=Array.from({length:M},()=>[0,0]),val=seed;
 for(let x of cyc){val=add(mul(a,val),mul(src[x],factor));f[x]=val}
 if(sub(val,seed).some(Boolean))throw Error('cycle');
 for(let x of cyc){
  if(x%3===1&&sub(f[x],mul(a,f[2*x%M])).some(Boolean))throw Error('parity');
  checks++;
 }
 if(old)for(let x=1;x<M/3;x++)if(x%3){
  let y=add(add(f[x],f[x+M/3]),f[x+2*M/3]);
  if(sub(y,mul(mul([3,0],factor),old.f[x])).some(Boolean))throw Error('projection');
  checks++;
 }
 old={f,den};
}
console.log({checks});
```
