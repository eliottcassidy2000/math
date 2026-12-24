# Sharp quarter extremizers and an eighth gap for named Collatz parity words

The [Plasma late-sign affine law](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/late_parities.tex#L107-L172) compares one sign. Here the comparison is the entire named XOR pattern of shortcut parities, following the four-bit quarter bound.

Let Y be Haar on Z₂, c an odd 2-adic translation, and P_L(Y) its first L parity bits, earliest bit at index 0. For every L≥6:
* Exactly when c≡±1/3 mod 2^(L−1), the largest atom of P_L(Y) XOR P_L(Y+c) has probability 1/4.
* In that case it is unique, with low two bits 11, all later bits zero except for a possible top-bit toggle depending on the lift of c mod 2^L. Every other atom has probability ≤1/8.
* For every remaining odd translation all atoms have probability ≤1/8.

Thus the quarter bound is isolated, not approached by intermediate atom sizes.

## Base and propagation

At L=6 the exact parity bijection gives four maximizing translation classes mod64, c=11,21,43,53, exactly the ±1/3 classes mod32. The patterns are respectively 35,3,3,35. All other atoms, including all nonmaximal ones on those four rows, have count ≤8 out of 64. The replay below checks all 2,048 pairs.

For c0=1/3, the quarter of inputs Y≡2 mod4 has parity prefix 01 in chronological order (even,odd), while Y+c0 has prefix 10. They meet exactly after two shortcut steps: T²(Y)=(3Y+2)/4=T²(Y+1/3). For −1/3 use the translated swapped cylinder. On this cylinder, perturbing c0 by a multiple of 2^(L−1) shifts the common time-two site by 3/4 times the perturbation, causing only a possible final-bit flip. Consequently the quarter atom persists at length L exactly as stated for these congruences.

Induct from L to L+1. Any candidate for a larger atom than 1/8 must extend the unique quarter atom from L. If c≡±1/3 mod2^L it persists by the meeting-cylinder argument. In the other lift c=c0+2^(L−1)u, u odd, the two sites on that cylinder differ after two steps by 3·2^(L−3)u (with the same unit conclusion on the swapped cylinder). Their next L−3 parities agree, followed by a forced mismatch at the final old bit (index L−1). At the following bit the two discrepancy possibilities have equal mass: after a common prefix the unread quotient is Haar, and at an odd translation the next step's parity difference depends nontrivially on the current fair parity. Explicitly for odd δ, the two possible post-step gap residues mod2 are (3δ+1)/2 and (δ−3)/2, whose difference δ+2 is odd. Thus the quarter cylinder divides in half; no other old atom can increase. This proves the full dichotomy.

## General translation with an initial valuation

Let c=2^v c0 with c0 odd, and total length R, L=R−v≥6. Condition on the common first v parities; the remaining site is Haar and the remaining relative translation is 3^J c0, where J is the count of odd inputs in that prefix. Thus every named XOR pattern has probability at most
  1/8 + (1/8) Pr_{J∼Bin(v,1/2)}(3^(J+1)c0 ≡ ±1 mod 2^(L−1)).
For a fixed nonzero **ordinary integer** c, this exceptional binomial mass eventually vanishes: every one of the finitely many nonzero integers 3^(j+1)c0±1 fails divisibility by a sufficiently high power of two. Hence once L−1 exceeds the maximum of their 2-adic valuations, every named full-pattern atom has probability at most 1/8. This is a Haar bound at a fixed gap, not an exclusion of any actual positive pair or a Collatz proof.

## Exact base replay
```js
function P(x,L){let w=0;for(let i=0;i<L;i++){let e=x%2;w|=e<<i;x=e?(3*x+1)/2:x/2;}return w}
let N=64,V=Array.from({length:N},(_,x)=>P(x,6)),max=new Map();
for(let c=1;c<N;c+=2){let H=Array(N).fill(0);for(let x=0;x<N;x++)H[V[x]^V[(x+c)%N]]++;for(let k=0;k<N;k++)if(H[k]>8){if(H[k]!==16||max.has(c))throw Error("base");max.set(c,k)}}
if(String([...max])!=='11,35,21,3,43,3,53,35')throw Error("base list");
```

Archive lenses: [literal parity and dyadic clock](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_dyadic_energy_breaks_20261013.md), [source-preserving ternary refinement](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_wavelet_energy_20261013d.md), and [signed macro translation overlaps](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/research/lagrange-plasma-signed-macro-translation-exact-overlap.md) distinguish exact source compatibility from a scalar match. The next test is classifying the surviving eighth atoms by coalescence and genuinely nonmeeting arithmetic histories. Such a classification could help the permanent-pair extraction without claiming all integer gaps are typical.
