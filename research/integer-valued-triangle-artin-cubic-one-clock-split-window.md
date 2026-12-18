# A universal one-clock Artin cubic read staying inside the observation window

The [quadratic-delay cubic read](https://github.com/eliottcassidy2000/math/blob/96d6a863941698740632680e5f8983a7365522e5/research/integer-valued-triangle-artin-cubic-correlation-and-fault-tolerant-toeplitz.md) remembers signed divisor weights without naming ordinates. [Euler’s slope average](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5d3f73b55d8c6f02e75d6d621de63c9808d8107a/sources/split-witt-artin-cubic-linear-irrational-clock.md) shortens the latest input time from order T² to 3T, using a second averaging variable. There is a deterministic **single-variable** comparison that uses nothing beyond T+|s|, and agrees with the same cubic signed measure. A fully discrete version avoids integer-time aliasing too.

Suppose G(t)=R(t)+o(1), R(t)=sum_γ a_γ exp(iγt), with a_γ real and sum|a_γ| finite, as for the filtered signed Artin response after the divisor-location test. Then, for fixed lag s,

    lim_(T→∞) (1/T) ∫_1^T G(t+s) conj G(t−√t) conj G(√t) dt
      = sum_γ a_γ³ exp(iγs).

All three inputs use the same window: the old time t is split into two pieces, and t+s is the latest possible read up to the fixed lag. Each piece tends to infinity, so the o(1) error does not affect the mean. A triple of frequencies (γ,η,κ) gives phase
`(γ−η)t+(η−κ)√t` and a fixed factor exp(iγs). If γ≠η the derivative tends to the nonzero constant γ−η and is monotone, which implies cancellation on a late interval by integration by parts. If γ=η but η≠κ, substitute u=√t and integrate 2u exp(i(η−κ)u), getting O_(η−κ)(√T). Only the exact three-way match survives. Absolute convergence justifies averaging the full spectrum.

The unbounded but sublinear split breaks the fixed-slope resonance without needing to know zero ordinates. One cannot replace √t by log t using the same unweighted Cesàro mean: an unmatched phase b log t has average T^(ib)/(1+ib)+o(1), not zero. In contrast any fixed t^a with 0<a<1 works by the same integration and phase estimates.

## Fully discrete version

Set t_n=n+√n and v_n=n^(1/3). Then
```
    lim_(N→∞) (1/N) sum_(n≤N)
          G(t_n+s) conj G(t_n−v_n) conj G(v_n)
      = sum_γ a_γ³ exp(iγs).
```
The frequency phase has the form A(n+√n)+B n^(1/3), with A=γ−η and B=η−κ. If A is not a multiple of 2π, use bounded geometric sums of exp(iAn) followed by partial summation; the total variation of exp(i(A√t+B t^(1/3))) to N is O_(A,B)(√N), so the normalized sum vanishes. If A is a nonzero multiple of 2π, the drift A√n remains; compare the sum to its integral with O_(A,B)(√N) discretization error, and integrate by parts using the eventually monotone derivative asymptotic to A/(2√t). This gives O_(A,B)(√N). If A=0 and B≠0, the same argument gives O_B(N^(2/3)). This treats every real spectrum, not almost every chosen slope. The largest input is N+√N+|s|. The separate √n drift is needed because the unshifted n ruler can alias, as the replay shows.

## Quantitative finite-window check

For a finite frequency window |γ|≤B₀ with least nonzero separation δ, the first continuous test's nondiagonal contributions have magnitude at most

    4/(δ√T) + [max(1,(2B₀/δ)²)+6/δ]/T

each. The first term covers a pure √t phase; for a linear coefficient of magnitude at least δ, the second bound splits off the short initial interval until that derivative is at least δ/2 in magnitude and then integrates by parts. Multiply by the cube of the total absolute weight to bound the total off-diagonal error. Spectral tails and observation errors can be charged separately, exactly as in the [normalized Toeplitz witness](https://github.com/eliottcassidy2000/math/blob/96d6a863941698740632680e5f8983a7365522e5/research/integer-valued-triangle-artin-cubic-correlation-and-fault-tolerant-toeplitz.md). Thus the sign of an isolated negative atom can be checked with a finite named lag bank once the tail and finite-window errors are controlled. No uniform gap-free convergence rate is asserted.

## Archive transfers

- [Collatz same-address slopes and carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): a common leading slope need not identify a path. Here the lower-order carry is the separate phase that detects when only the first two frequency names agree.
- [Across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): the long and short sleeves are complementary pieces of the same address t, so their responses can be multiplied without looking outside that window.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): separate the first-order phase from the sublinear phase before aggregating. This turns an ambiguous fixed slope into two independent tests while keeping the signed cube, rather than a pair intensity.

The replay uses frequencies 0, 2π, and 4π to expose the plain integer ruler’s aliasing, then applies the deterministic fractional drift.

```js
const tau=2*Math.PI, F=[[0,2],[tau,-1],[2*tau,0.75]];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], conj=([a,b])=>[a,-b];
function G(t){let x=0,y=0;for(const [f,w] of F){x+=w*Math.cos(f*t);y+=w*Math.sin(f*t);}return [x,y];}
function mean(N,drift){const s=0.17,A=[0,0];for(let n=1;n<=N;n++){
 const t=n+(drift?Math.sqrt(n):0),v=Math.cbrt(n);
 const w=mul(mul(G(t+s),conj(G(t-v))),conj(G(v)));
 A[0]+=w[0]/N;A[1]+=w[1]/N;
}return A;}
const target=F.reduce(([x,y],[f,w])=>[x+w**3*Math.cos(0.17*f),y+w**3*Math.sin(0.17*f)],[0,0]);
const err=v=>Math.hypot(v[0]-target[0],v[1]-target[1]);
const result={target,plainError:err(mean(100000,false)),driftError:err(mean(100000,true))};
if(result.driftError>0.15||result.plainError<1)throw Error(JSON.stringify(result));
console.log(result);
```

This is a data-window and sign-readout theorem after the Artin divisor-location test, not an Artin positivity proof.
