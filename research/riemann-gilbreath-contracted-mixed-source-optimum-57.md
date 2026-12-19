# Contracted Gilbreath source observer: exactly 57 mixed reads

Combining [Littlewood's shared-source contraction](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) with [the optimal mixed anchor-gap dynamic program](https://github.com/eliottcassidy2000/math/blob/82876fab7d317012ba3e4987ad136f0f539ba9af/research/riemann-gilbreath-mixed-prime-anchor-gap-optimum.md) gives exactly **57** additional source reads. One optimum has 30 prime anchors and 27 individual gaps. The last anchor is after 2,616 gaps, though uncapped dangerous positions extend as far as source 4,090, indexed from zero.

The models compose because the dynamic program uses only the array of per-source allowances and the independent upper caps on unqueried sources. Contracting a two-level cell before computing the allowances changes this array but not the block-price proof or the segmentation optimum. This improves 78 anchor-only and 83 gap-only within the same contracted observer. It does not establish a lower bound for certificates that add new joint constraints or for probe address discovery. Measured interior colors are still supplied.

## Reproduction

Run Littlewood's replay through the line defining `need` in its modulus-eight outer loop. Within that loop, take `const q=Q,allowed=allow;` and run the mixed DP from the linked note, replacing its final assertion by:

```js
if(end!==4091||last!==2616||anchors!==30||gaps!==27||
   dp[last]+remain[last]!==57)throw Error("unexpected contracted replay");
console.log({anchors,gaps,total:anchors+gaps});
```

The threshold-four sentinel is unchanged: any dangerous allowed quotient is below its cap, which is at most four.
