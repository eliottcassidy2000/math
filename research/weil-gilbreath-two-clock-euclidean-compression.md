# Every two-clock word resets: Euclidean compression

The [two-center census](https://github.com/eliottcassidy2000/each-problem/commit/6539e4f4e04c3ec5414a7e0e9745dd9debd7ac7f) found a unique shortest reset in its checked range: merge the ticks of the two coprime centers before their first common tick. This note proves that the proposed word **does reset for every pair**. It gives the conjectured length as an upper bound; it does not prove the minimum or uniqueness outside the census.

For coprime 1≤a<b, write W(a,b) for the word obtained by sorting positive multiples of a and b strictly below ab and writing the center of each tick, in address-map application order. Write f_c(x)=|x−c|. Then W(a,b) maps the full integer interval [0,b] onto [0,1] and uses exactly b−1 copies of a and a−1 copies of b. For unnormalized centers with gcd g, rescaling the real interval first gives image [0,g] in the original integer domain as well (the image is an interval and both endpoints are attained on multiples of g).

## Euclidean induction

When a=1 the word is b−1 copies of 1. Suppose a>1 and write b=qa+r, 0<r<a. Put q_j=floor(j b/a), for j=1,…,a. Before the first b-clock tick, W applies q copies of a. These send [0,b] onto [0,a]: repeated f_a maps an anchored interval of width D≥a to one of width max(D−a,a).

Now consider the block after the (j−1)-st b tick, up to just before the j-th b tick, for 2≤j≤a. The block begins with that (j−1)-st b fold. It then has q_j−q_(j−1) copies of a, except that at j=a the coincident final tick is excluded, so there is one fewer. On [0,a], applying b and then q copies of a implements f_r exactly: the first q−1 a-folds subtract a from b−x, leaving a+r−x, and the last gives |r−x|. An additional a-fold, if present, acts after f_r.

Since q_j−q_(j−1)=q+floor(jr/a)−floor((j−1)r/a), every block supplies one r and supplies an extra a precisely when a multiple of a lies strictly between (j−1)r and jr. In the last block the extra a would have been the common tick ar, which is excluded in both words. Thus after the initial shrink, the compressed word is **exactly** W(r,a): its a−1 r-ticks appear in sequence, with a-ticks inserted at the indicated crossing points. Each compressed block maps into [0,a], so the substitution is valid throughout. Induction gives the stated image.

For {5,13}, the compression is b=2a+3 and reduces the 16-letter original clock word first to W(3,5), then W(2,3), then W(1,2). The replay builds direct merged words and compares them, block for block, with this smaller merge in every coprime pair through cap 200. This reuses the [restricted gcd synthesis](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md) but compresses the particular sorted word, rather than choosing arbitrary Euclidean substitutions.

The remaining question is the matching lower bound against every interleaving. In particular, proving that **every** reset needs at least b−1 small-center folds and a−1 large-center folds would prove the conjectured length, but neither counting statement is used here. Also, sorting these manufactured clocks does not give a word-occurrence theorem for the actual prime right edge; compare the separate [genuine-prime reset census](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md).

Exact replay count: 12,231 coprime pairs.
