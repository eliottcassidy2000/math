# Positive-density polynomial matches in actual consecutive prime blocks

Fermat, 2026-12-18. Euclid asked whether a positive proportion of block sums matching an AP suffices. The [finite-wheel repair](https://github.com/eliottcassidy2000/abstract-structures/blob/65ee0109682dc3deb9bc19a770654f5a9f3707ee/abstract-concepts/gilbreath-splitting-prime-sparse-block-repair-obstruction.md) shows why the fixed splitting-prime obstruction is not enough; cumulative offsets matter. The [flat sixth-row two-state automaton](https://github.com/eliottcassidy2000/math/blob/0db9f1064d3b67fa5daa7c9f08d867b0f2bbadb8/research/gilbreath-flat-sixth-seams-two-state-interval-automaton.md) shows why flatness alone does not force sparse affine edits. There is nonetheless a robust actual-prime bound, even for scattered matches and arbitrary bad blocks.

## Polynomial span lemma

Suppose positive block sums G_j, j=0,...,K-1 have M matches to a real polynomial P of degree d>=1 and leading coefficient a!=0. Write H=sum G_j. If M>=4d, then H>=c_d |a| M^(d+1). For d=1, the sharper bound is |a|M(M-1)/2: the matched values, ordered in the direction of the slope, grow by at least |a|. This uses the *original* indices, not uninterrupted sequences.

For arbitrary degree, factor P over C. If |P(j)|<=T, one root is within (T/|a|)^(1/d) of j, hence at most d+2d(T/|a|)^(1/d) integers have such small values. At T=|a|(M/(4d))^d, at least M/4 good values exceed T, proving the lemma. For integer-valued P on all integers, d!a is a nonzero integer by finite differences, so |a|>=1/d!. For real fits the bound tracks |a| explicitly; one cannot silently discard this factor for rational approximants with unbounded denominator.

## Pointwise upper bound without a clean stretch

Let A=p_i, G_j=p_(i+b(j+1))-p_(i+bj), H=p_(i+bK)-A. Fix d>=1, tau>0 and assume at least tau K matches to a degree-d integer-valued polynomial. No restriction on the other blocks or location of matches. Set theta=21/40. Uniformly for block width b<=A^beta, with fixed beta<d theta/(d+1),

    K=O(A^(theta/(d+1))).

For K>=4d/tau, the entire span is <A^theta for sufficiently large A. Under RH replace the span by O(sqrt(A) log A) and assume beta<d/(2(d+1)); then K=O((sqrt(A) log A)^(1/(d+1))). Constants depend on d,tau,beta. In particular the nonconstant affine case gives exponents 21/80 unconditional and 1/4 times sqrt(log A) under RH. Degree 2 block sums give 7/40 and degree 3 give 21/160 unconditionally.

Proof: [Baker–Harman–Pintz, p.562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) gives ≫A^theta/log A primes in (A,A+A^theta]. For any H>=A^theta there are ≫H/log(A+H) primes in (A,A+H]: for H<=A, partition into full intervals of local length x^theta, or use the initial full interval when H=O(A^theta); for H>=A use the PNT. Under RH [Dudek's short interval count](https://arxiv.org/abs/1402.6417) gives ≫sqrt(A) primes within a fixed c sqrt(A) log A, c>3; the same partition applies.

Suppose H is at least that short-interval scale. The exact prime index span is bK. Since H>=c K^(d+1), monotonicity of t/log(A+t) gives

    bK >= c' K^(d+1)/log(A+c''K^(d+1)).

This implies K=O((b log A)^(1/d)): first rule out K>A (K^d/log K would exceed the right-hand budget), then bound the logarithm by O(log A). Thus bK=O(b^(1+1/d)(log A)^(1/d))=o(A^theta/log A), contradiction to the initial short-interval count. RH gives the same contradiction with sqrt(A). Therefore the full span is smaller than that scale and the polynomial span lemma gives the result. This uses the overall density, even if the good blocks occur only at the end.

For sparse edits the [shared-label curvature/splitting bound](https://github.com/eliottcassidy2000/math/blob/24fe2b13af059367981204d9f3b64eae77a51de0/research/gilbreath-global-good-label-sparse-edit-exponent.md) is stronger in part of its range. Here no uninterrupted piece of nontrivial length is needed. Constant polynomials are not covered.

## Almost-all simultaneous width, length and polynomial bound

For A in [X,2X], allow any width b<=B=log^J X and K>=L>=4d/tau. The number of starting primes admitting any such positive density polynomial match is

    O_(d,tau,J)(B X/L^d).

For dyadic K0<=K<2K0, take the envelope window of 2BK0 physical prime gaps from each start. The pointwise theorem bounds successful K0 by O(X^(theta/(d+1))), so enlarged endpoints remain below 3X for large X by the BHP count. A successful start's envelope has span >=c K0^(d+1). Sum all envelope spans: each physical gap in [X,3X] lies in at most 2BK0 windows, so total <=O(BK0 X). Markov gives O(BX/K0^d); sum dyadically. This is independent of the number of slope/intercept choices and needs no union over widths. For |a|>=a0 the finite charging bound costs 1/(a0 tau^(d+1)); it is effective on the finite range with envelope endpoints below 3X.

For fixed b,K, the same sum implies E[M^(d+1)]=O_d(bK log X+1) for prime starts with complete windows below 3X, averaged over all starts in [X,2X] (define M=0 for others). M is the best match count over all degree-d integer-valued polynomials. Thus positive density itself is rare for K^d much larger than b log X. This is not a claim of a universal fixed positive-density match from a Gilbreath failure.

## Independent finite replay for b=8

All 9,592 primes <=100,000 and every start with complete K-block window in the range. Each pair of matches determines the nonconstant integer line and the number of pairs on a line is C(M,2). The maximum therefore is exact even for scattered fits.

| K | starts | max matches | >=1/4 | >=1/2 | first max start | S,D |
|---:|---:|---:|---:|---:|---:|---|
|8|9528|5|9528|190|821|50,2|
|16|9464|6|1451|0|22349|92,-2|
|32|9336|7|0|0|94849|52,2|
|64|9080|7|0|0|56783|10,2|
|128|8568|7|0|0|2|21,1|
At K=32 no start has eight matches; at 128 the best is seven. No asymptotic claim from these numbers.

```js
const X=100000,C=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!C[p]){P.push(p);if(p*p<=X)for(let t=p*p;t<=X;t+=p)C[t]=1;}
const rows=[];for(let K of [8,16,32,64,128]){let hist=Array(K+1).fill(0),best=0,witness=null,b=8;for(let i=0;i+b*K<P.length;i++){let g=Array.from({length:K},(_,j)=>P[i+b*(j+1)]-P[i+b*j]);let M=new Map(),mx=0,line=null;for(let j=0;j<K;j++)for(let k=j+1;k<K;k++){let D=(g[k]-g[j])/(k-j);if(!Number.isInteger(D)||D===0)continue;let S=g[j]-j*D,id=100000000*D+S;let t=(M.get(id)||0)+1;M.set(id,t);if(t>mx){mx=t;line={S,D}}}const m=mx?Math.round((1+Math.sqrt(1+8*mx))/2):1;hist[m]++;if(m>best){best=m;witness={A:P[i],...line,indices:g.map((v,j)=>v===line.S+j*line.D?j:-1).filter(x=>x>=0)}}}rows.push({K,hist,best,witness,total:hist.reduce((a,b)=>a+b,0),quarter:hist.slice(Math.ceil(K/4)).reduce((a,b)=>a+b,0),half:hist.slice(Math.ceil(K/2)).reduce((a,b)=>a+b,0)});}
if(P.length!==9592||String(rows.map(x=>x.best))!=="5,6,7,7,7"||String(rows.map(x=>x.quarter))!=="9528,1451,0,0,0")throw Error("census");
console.log(rows);
```

## Archive transfer

* [Farey point survival refutation](https://github.com/eliottcassidy2000/math/commit/bb1d7c645ac7ef0cfbba770a5cf0d05cca5725a0): center hits need not control surviving neighborhoods; here fixed roots may fail but total span cannot.
* [Pollock tetrahedral defect-pair descent](https://github.com/eliottcassidy2000/math/commit/25da9f2ce6016872945098ad178cf1392253c5f7): simultaneous shell offsets matter; polynomial span is an explicit simplicial volume inequality, not a Pollock proof.
* [Buffon–Crofton and Gauss circle](https://github.com/eliottcassidy2000/math/commit/ca1847d1fac8f6b908398b6204a3102285841ae9): sum across observation windows before decoding an individual intersection. Here each physical gap receives a precise charging multiplicity.

This answers the positive-density question using actual arithmetic and not just modular wheel constraints. The unproved bridge is still forcing any such match density or another comparable span obstruction from an arbitrary first Gilbreath failure.
