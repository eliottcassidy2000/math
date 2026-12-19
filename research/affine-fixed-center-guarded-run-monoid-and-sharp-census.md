# Affine fixed centers: guarded runs, exact census, and a density dichotomy at every radius

This extends [Gauss's five-position density census](https://github.com/eliottcassidy2000/math/blob/8413f097ef6d30eaa216f368789e5743bae92988/research/gauss-radius-two-affine-center-density-and-balanced-control.md) and [two-tap Zeckendorf control](https://github.com/eliottcassidy2000/math/blob/2f582aa66afadae8f5501f48cfbe292aa6f0ba53/research/gauss-affine-3-to-5-single-seed-zeckendorf-control.md). The model is affine binary finite-stencil automata started at a single live cell, not nonlinear Rule 30.

Let P(z) be the homogeneous Laurent stencil in F₂ with support in [−R,R], R≥1, and c(t)=[z^0]P(z)^t. Whenever R a<2^k,
    c(a+2^k b)=c(a)c(b).
Indeed P^(2^k b)=P(z^(2^k))^b by Frobenius, and no nonzero exponent of P^a can cancel a multiple of 2^k. Therefore any binary separator of ceil(log₂ R) consecutive zero bits cuts the address into independent blocks for this observable. In particular at R=2 every zero is a separator, and c(t) is the product of q(l)=c(2^l−1) over maximal runs of ones of lengths l in t.

## Exact five-position languages

Mask bits from least to most significant are the offsets −2 through 2. For B_n the number of live times in [0,2^n), the full list is:

| Masks | Allowed positive run lengths | Generating function sum B_n x^n |
|---|---|---|
| 4,5,6,7,12,14,20,21,28,31 | All | 1/(1−2x) |
| 0,1,2,3,8,10,16,17,24,27 | None | 1/(1−x) |
| 15,30 | Only 1 | (1+x)/(1−x−x²) |
| 9,18,19,25 | Even | 1/(1−x−x²) |
| 11,26 | Not 1 mod 3 | (1+x²)/(1−x−2x³) |
| 13,22,23,29 | Not 2 mod 3 | (1+x)/(1−x−x²−x³) |

For a run set with series A(x), split a padded word according to initial zero, an initial run followed by zero, or a terminal run. This gives B(x)=(1+A(x))/(1−x−xA(x)). The finite run-class test computes q by repeating the 1 transition in the five-dimensional coefficient dual (Gauss's recursion); it stops at exact state repetition, not at agreement for a selected range.
```js
const Q=["1/0","10/0","1/0","1/0","/1","1/1","/1","/11",
"1/0","/10","1/0","/101","/1","/110","/1","11/0",
"10/0","10/0","/10","/1010","1/1","1/1","/110","/110",
"1/0","/1010","/101","1/0","/11","/110","11/0","/11"];
for (let P=0;P<32;P++) {
 let s=4, seq=[], seen=new Map();
 while (!seen.has(s)) {
   seen.set(s,seq.length); seq.push((s>>2)&1);
   let v=0;
   for(let j=-2;j<=2;j++) if((s>>(j+2))&1)
     for(let u=-2;u<=2;u++) if(((P>>(u+2))&1) && !((j-u)%2))
       v^=1<<((j-u)/2+2);
   s=v;
 }
 const i=seen.get(s);
 if(seq.slice(0,i).join("")+"/"+seq.slice(i).join("")!==Q[P]) throw P;
}
```
The two Fibonacci classes share the same growth but read different binary languages (a length-two run separates them). The other sparse infinite classes have respective growth constants, per binary digit, given by the positive roots of λ³−λ²−2 and λ³−λ²−λ−1. Thus the previously balanced mask 11, with constant one added, has an exact source of departures from alternation: a time departs iff it has no run of ones of length 1 mod 3.

## All-radius dichotomy

Either c(t)=1 for all t, or there is a positive m with c(m)=0. In the latter case pad the binary word of m on both sides with g=ceil(log₂ R) zeros. A time whose binary expansion contains that guarded block has c(t)=0 by the cut identity, no matter what the other digits are. If the block length is ell, already the disjoint aligned locations show that at most (2^ell−1)^floor(n/ell) · 2^(n mod ell) of n-bit times remain. In particular the zero-background homogeneous center has density **zero or one at every finite radius**, with a power-saving count of live times in the sparse case. Adding an affine constant produces a uniform orbit on the background that is constant, eventually constant, or alternating; thus it changes the limiting black density only to 0, 1/2, or 1. Every balanced affine example here differs from a period-two tape on a density-zero set, so its fixed-lag signed correlation tends to (−1)^lag, despite its possible aperiodicity.

This control separates balance plus aperiodicity from mixing. Formal archive routes: [guarded Zeckendorf](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [same-address carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [persistent versus finite masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). Rule 30's live [10-pair sources](https://github.com/eliottcassidy2000/math/blob/41450d713f5bed7d8a41f80f60c6120c389eac07/research/rule30-quiescent-permutive-family-and-gilbreath-source-cone.md) do not obey this Laurent-product argument.
