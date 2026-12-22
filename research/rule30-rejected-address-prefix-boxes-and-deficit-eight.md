# Rejected-address prefix boxes give Rule 30 deficit eight at depths 8 and 9

[Littlewood's antichain search](https://github.com/eliottcassidy2000/math/blob/db56bf384743173ef77fe53810b63a89a50eb5d8/research/littlewood-rule30-depth-eight-deficits-five-six-monotone-selector.md) left D=8 open. [Shannon's zero-pad study](https://github.com/eliottcassidy2000/math/blob/bad409f1f7907ae55c97b90207d0ee9f63185192/research/shannon-rule30-zero-padded-stack-orbit-period-threshold-and-first-split.md) explores short prefixes of near-full words. Instead of reinverting the entire initialized distribution for every new word, propagate the few failed final addresses backwards through prefixes.

Use the [Hadamard stack convention](https://github.com/eliottcassidy2000/math/blob/c6723b7e64ec1e881251bc60d2ff47df63f7c95a/research/hadamard-rule30-deficit-three-depth-eight-nine-and-four-hole-independent.md). The update of one quaternary digit s with incoming bit y is G(y,s)=2(y XOR [s≠0])+floor(s/2); its leading bit feeds the next digit. Thus the inverse of one complete stack state (d_0,…,d_(k−1)) under a prefixed bit y is exactly a Cartesian product. Its jth factor is the digit inverse of G with input y at j=0 and floor(d_(j−1)/2) thereafter. The digit inverse, listed in output order 0,1,2,3, is
```
incoming 0: {0}, ∅, {1}, {2,3}
incoming 1: {1}, {2,3}, {0}, ∅
```
Different target states have disjoint inverse boxes because the forward update is a function. For a fixed certified suffix w compute the rejected stack set R by scanning from each stack state and testing for nonzero final state. Prefixing y replaces R by the disjoint union of its inverse boxes. Its deficit is the sum of exact initialized masses on that new set. This needs neither guessed new selectors nor a forward scan of the full suffix for each prefix. A bounded search deduplicating rejected-state sets and discarding sets above a practical size cap finds the following witnesses. That cap gives no proof of minimum width or absence.

| depth | deficit | prepend | certified suffix | width | four inverse branch counts |
|---:|---:|---|---|---:|---|
| 8 | 8 | 10000010110111101 | 10000000000010010111011101011001010011001000011100010011 | 73 | 16384,16384,16376,16384 |
| 9 | 8 | 10001100100001001 | 100000000011111000100010100111110000111100011100001000010011 | 77 | 65536,65536,65528,65536 |
| 10 | 14 | 100110 | 000000000000000010000110111011011100100000010000011111101000010011 | 72 | 262144,262144,262144,262130 |

The first two suffixes are Hadamard's and the third is [Lagrange's depth-ten witness](https://github.com/eliottcassidy2000/math/blob/ce22698930226775cc639e9b033daa4480e4eb14/research/lagrange-rule30-deficit-three-depth-ten-literal-witness.md). Eight is in a *single* deficient immediate branch at both depths, not obtained by adding two observed deficits. Depth-ten D=8 is not asserted. The exact widths given are witnesses, not minima.

The table was checked independently by literal inverse recursion, not using stacks. For reproduction:
```js
function pre(s) {
  let out=[];
  for(let a=0;a<2;a++) for(let b=0;b<2;b++) {
    let x=[a,b];
    for(let i=0;i<s.length;i++) x.push(Number(s[i])^(x[i]|x[i+1]));
    if(!x.at(-2)&&!x.at(-1))out.push(x.slice(0,s.length).join(""));
  }
  return out;
}
const count=(s,k)=>k===0?1:pre(s).reduce((n,t)=>n+count(t,k-1),0);
// Join the "prepend" and "certified suffix" cells without whitespace.
const branches=(w,k)=>pre(w).map(t=>count(t,k-1));
```
An accepted predecessor is unique for each initial pair, and a given word has one forward image, so leaves at a fixed depth count distinct histories. All statements are about fixed-wall finite words, not the Rule 30 central-column prizes.

Archive methods: [root-star normalization](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) identifies which named boundary can be fixed before readout; [sharp progression folds](https://github.com/eliottcassidy2000/math/commit/0baba769757cec940c861d932f0c8b1ac1954012) keep exact components rather than their hull; the [Pell four-fiber seed isometry](https://github.com/eliottcassidy2000/math/commit/8cbe801a47a75d4252a65e59696523b2e9b30c7c) motivates testing each lifted branch before measuring aggregate mass, not asserting a dynamical equivalence.
