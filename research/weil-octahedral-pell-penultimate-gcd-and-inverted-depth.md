# The octahedral Pell gap register inverts the depth bit

Starting from the [seven-octahedral Pell family](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md), apply adjacent absolute differences to its sorted seven shifted indices. At the penultimate two-cell row, the gcd is 2 at even iterates and 4 at odd iterates once j≥2. No odd prime divides both cells. This is an exact synthetic gap law, not a bound for prime gaps.

## A finite transient and a stable sign chamber

Use (K,U)=(20,15) initially and matrix ((79,26),(240,79)); m=12K and 120K²−13U²=45075. From j≥2, K≥311240 and 3.01 K<U<3.1 K by the norm. In increasing order the labels are (13K−U,11K−64,11K+64,12K−1,12K,12K+1,13K+U). Numbering the gap row depth zero, the successive rows are:

- depth 0: (U−2K−64,128,K−65,1,1,K+U−1);
- depth 1: (U−2K−192,K−193,K−66,0,K+U−2);
- depth 2: (U−3K+1,127,K−66,K+U−2);
- depth 3: (U−3K−126,K−193,U+64);
- depth 4: (4K−U−67,U−K+257).

The signs follow from the displayed ratio bounds; in particular U−3K>126. The two startup rows at depth 4 are (59,2) and (1726,4272). The apex for j≥2 is 2U−5K+324 and grows without bound.

## Exact odd exclusion and dyadic complement

If an odd p divides both depth-four cells, their sum 3K+190 excludes p=3. The remaining possibilities require 3K=−190 and 3U=−961 mod p. The invariant then forces p | 120·190²−13·961²−9·45075=−8079448=−8·13·77687. The two odd prime candidates are absent from the seed orbit: periods are 13 and 8632, neither having the prescribed pair. A finite replay follows below. Modulo 8 the state cycle is (4,7),(2,1),(0,7),(6,1); the gcd valuation alternates 1,2,1,2. On the odd phase K≡2 mod 4, so v₂(m)=3. On the even phase K≡0 mod 4, so v₂(m)≥4.

Thus **a two-cell mod-4 run in these indices detects the lowest octahedral interaction depth**, not a deeper one. In [the pinned chart's local common-lattice test](https://github.com/eliottcassidy2000/math/blob/1ba9f7903634afc7f13d5c7182ef5af95a9e582a/research/hardy-pollock-pinned-cubes-ternary-register-no-vieta.md#the-octahedral-counterpart-freezes-at-2-rather-than-3), the common FCC/BCC lattice is locally possible exactly when 16 divides m. On this orbit, after the two startup steps, that local admission is exactly the *complement* of the two-cell mod-4 run. There is no claim that the admitted steps have a common-lattice integral packet.

## Three archive checks

- The [five-index Pell gap law](https://github.com/eliottcassidy2000/math/blob/4e32f21a1e928f085251a2665f0d4d5d9e996357/research/weil-pollock-pell-gilbreath-two-cell-run-and-phase-collision.md) had two surviving odd moduli after substituting into the invariant. Here *both* odd candidates fail when we retain the named orbit. Norm and orbit are separate tests.
- [Dyadic-depth spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/400200bee0cb2ba7b12c8b1c7455330f0e981d94/concepts/pollock-local-vs-global/octahedral-pell-dyadic-depth-spectrum.md) tracks unbounded higher lifts. The 4/2 read compresses all deeper levels to one value. The [Pisano return work](https://github.com/eliottcassidy2000/math/blob/b23722bbeb98a89084bc9f6edf4d8a982ce50d2b/05-knowledge/results/strong_balance_pisano_golden_eleven_20261014.md) similarly insists on distinguishing base return from lift, rather than inference from period alone.
- The [actual-prime wedge](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/research/gilbreath_modular_run_boundaries_almost_all_short_intervals_20261214.md) tracks divisibility with inherited signs; even two near-apex cells with no common odd prime here do not imply a small apex. The norm certificate has no established prime analogue.

```js
for(let d=2;d*d<=77687;d++) if(77687%d===0) throw Error(d);
for(const [p,T] of [[13,13],[77687,8632]]) {
 let k=20%p,u=15%p;
 for(let j=1;j<=T;j++){
   if((4*k-u-67)%p===0&&(u-k+257)%p===0) throw Error([p,j-1]);
   [k,u]=[(79*k+26*u)%p,(240*k+79*u)%p];
   if((k===20%p&&u===15%p)!==(j===T)) throw Error([p,j]);
 }
}
```
