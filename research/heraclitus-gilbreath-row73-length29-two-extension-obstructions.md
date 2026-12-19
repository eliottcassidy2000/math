# Two ruled-out routes for the remaining 29-bit, 64-word row-73 question

December 19, 2026. In the uniform nonlinear report model for a six-digit Gilbreath row-73 observer, [Riemann settled distances at least 15](https://github.com/eliottcassidy2000/math/blob/f37de0ae7928d4eae548c1a0f55e49179c7710eb/research/riemann-gilbreath-row73-six-digit-nonlinear-distance-law.md), and [Hardy's source audit settled 7–12](https://github.com/eliottcassidy2000/math/blob/4ea02c1ba0934e529d476b33a96d8261a4ab2bfe/research/hardy-row73-nonlinear-64-word-small-distances-literature.md). The gap at 13 and 14 is one existence question: are there 64 length-29 binary words with minimum distance 14? At length 28 and distance 14 the unit-vector Gram bound gives at most 56; at length 30 an affine evaluation code on five bits punctured twice gives 64 with distance 14. Parity extension and puncturing give the companion length-28 versus length-29 question at distance 13.

## The recent 65-word construction cannot be extended in place

[Ota, Osa and Harada's explicit list](https://arxiv.org/html/2610.11609v1#S4) gives 65 words at length 25 and distance 11. I independently compared all 2,080 pairs after parity extension and verified length 26 and minimum distance 12. It is tempting to retain 64 words and add a three-bit suffix to each. The following rules that out, for **any choice of the excluded word** and even with arbitrary nonlinear suffixes.

In the published ordering, words 1–5 and words 6–10 give two vertex-disjoint five-cliques of distance-12 pairs in the parity-extended code. At least one clique survives a single deletion. Its five added suffixes would have pairwise distance at least two. Partitioning the three-dimensional binary cube into the four edges obtained by flipping the first coordinate shows that such a suffix set has size at most four. Hence no such extension achieves the target.

The witnesses can be checked without copying the published code into this repo. Pass the decimal list in the source's length-25 declaration as `words`:

```js
function check(words) {
 const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
 if(words.length!==65||new Set(words).size!==65||words.some(x=>!Number.isInteger(x)||x<0||x>=2**25))throw Error("list");
 const w=words.map(x=>2*x+(pc(x)&1));
 let d=Infinity;
 for(let i=0;i<w.length;i++)for(let j=0;j<i;j++)d=Math.min(d,pc(w[i]^w[j]));
 if(d!==12)throw Error("distance");
 for(const s of [0,5])for(let i=s;i<s+5;i++)for(let j=s;j<i;j++)
  if(pc(w[i]^w[j])!==12)throw Error("missing obstruction");
 return {size:w.length,minDistance:d,disjointCliques:[[1,2,3,4,5],[6,7,8,9,10]]};
}
```

## Linear search cannot settle the length-29 case positively

[Grassl's binary linear table for length 29 and dimension 6](https://www.codetables.de/BKLC/BKLC.php?k=6&n=29&q=2) gives maximum distance **13**, not 14. A successful size-64 distance-14 construction at length 29 therefore cannot be linear or affine. The graph obstruction above only rejects appending three coordinates to the particular 65-word code, and the linear result only rejects affine constructions. Neither settles nonlinear existence at length 29.
