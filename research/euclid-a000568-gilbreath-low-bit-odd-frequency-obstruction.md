# A000568's first live bit defeats bounded Gilbreath gate banks

This connects the [even tournament sector arrival bit](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md) to the atlas [odd-frequency gate veto](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md) and the [common-path criterion](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md). It is a theorem about a bit tape made from tournament counts, not consecutive prime gaps or a proof of Gilbreath's conjecture.

For j≥2 put b_j=(A000568(2j)/2^j) mod 2. Set b_0=b_1=0 for convenience. Thus b_j=1 precisely at j=2 and at odd prime powers p^a≡3 mod 4 with p≡3 mod 4. Every even-cycle sector has this same tape shifted in the order coordinate after its own arrival zeros are removed. Let f_t=(I+S)^t b over F₂, with (Sb)_j=b_(j+1). This is exactly the parity row obtained by taking t absolute differences of normalized even-order tournament counts (up to the harmless initial conventions); no signs or magnitudes are being inferred from it.

## A surviving mod-three signal at every fixed fold

Let ζ be a primitive third root of unity and J_t the submasks of t. Fixed-modulus [prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html) gives
```
sum_(0≤j<N) b_j ζ^j = −(1+o(1)) N/(4 log N).
```
Indeed the prime mass splits equally between 7 and 11 mod 12, giving phases ζ and ζ²; higher powers contribute o(N/log N).

For fixed t, f_t(j) is the XOR of the b_(j+a) for a∈J_t. The integer XOR differs from their ordinary sum only at overlaps. For distinct fixed shifts a and a', simultaneous prime hits number O_t(N/log² N) by the standard fixed-pair [Selberg upper-bound sieve](https://arxiv.org/abs/math/0405581) (and for a nonadmissible pair the conclusion is trivial). Adding prime-power exceptions still gives o(N/log N). Hence
```
sum_(0≤j<N) f_t(j) ζ^j = −(1+ζ^−1)^t N/(4 log N) + o_t(N/log N),
weight(f_t[0,N)) ∼ 2^popcount(t) N/(2 log N).
```
The odd-frequency factor has modulus one, so no fixed fold cancels the leading signal. These fixed-order asymptotics make no claim for t growing with N. For t≤3 the distinct shifts are in distinct classes modulo four, so the sieve can be omitted.

## Quantitative failure of a small Pascal bank

Write R for the number of shifted Lucas masks in an XOR, with arbitrary shifts and no nesting assumption, and take N=2^h. On [0,N), the atlas block proof yields the uniform explicit bound
```
|sum (-1)^XOR ζ^j| ≤ 3^R · 2^h · 2^(−floor(h/B)),
B = ceil(log₂(2(R+1))).
```
For each subset of the R masks, split address bits into length-B blocks. A constrained block admits at most half the choices. An unconstrained block sums geometric phases over at most R+1 carry intervals, each of modulus at most one at order three. Thus every full block loses at least a factor two. The last partial block is bounded trivially and the XOR expansion costs 3^R. This is the atlas argument keeping its R-dependence. For any fixed odd modulus Q, the same formula holds at every nontrivial Q-frequency with B=ceil(log₂(C_Q(R+1))) and a fixed C_Q, by the same geometric-sum bound.

Since the sign Fourier sum on the tournament tape has size ∼N/(2 log N), every exact representation of its height-h dyadic prefix has
```
liminf_(h→∞) R(h) log₂(h)/h ≥ 1/log₂(3).
```
For if R were below (1−ε)h/(log₂(3) log₂ h) on a subsequence, B≤log₂ h+O(1) and the displayed upper bound would be o(N/log N). In particular, if this tape is installed in the certified binary gate lane, an arbitrary bounded-height companion cannot keep its named apex above 1 at sufficiently long dyadic horizons with any fixed cap: survival can spend at most M−2 charged gates, which by the common-path criterion give at most M−2 masks. The same inequality lower-bounds a growing survival cap. **This is a constructed input lane, not a claim that such a tournament tape occurs in the prime array.**

## Hamming robustness: the zero approximation is already asymptotically optimal

The result is not just an exact encoding obstruction. Fix t and let a competitor be any XOR of R fixed masks (or R below the preceding lower-bound threshold by a fixed relative margin). Pick a fixed squarefree odd Q with |J_t|phi(Q)/Q<1/2. Up to finitely many exceptions, a 1 of f_t can occur only in the union of the residue classes in which j+a is coprime to Q for at least one a∈J_t. This union has density at most theta=|J_t|phi(Q)/Q. The carry estimate at every odd Q-frequency says the competitor's V ones are equidistributed modulo Q up to o(N/log N), uniformly. Thus the overlap with f_t is at most theta V+o(N/log N). The Hamming distance is at least weight(f_t)+(1−2theta)V−o(N/log N), whereas the zero competitor has distance exactly weight(f_t). In particular a small mask bank cannot explain a positive fraction of the sparse hot bits without at least as many wrong positives elsewhere. At t=0, Q=3·5·7 already suffices.

## Finite cross-check

The code generates the structurally decoded low bits and reports their mod-three residue counts through N=2^20 sites at folds 0,1,5,8. It is not used to prove the asymptotics.
```js
const run = (h=20)=>{const N=2**h,K=N+64,S=new Uint8Array(K),b=new Uint8Array(K);for(let p=2;p*p<K;p++)if(!S[p])for(let i=p*p;i<K;i+=p)S[i]=1;b[2]=1;for(let p=3;p<K;p+=4)if(!S[p])for(let q=p;q<K;q*=p)b[q]=1;let out={};for(let t=0;t<=8;t++){if([0,1,5,8].includes(t)){const a=[0,0,0];for(let i=0;i<N;i++)a[i%3]+=b[i];out[t]=a;}for(let i=0;i<K-t-1;i++)b[i]^=b[i+1];}return out;};
console.log(run());
```
