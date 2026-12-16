# One clean branch raises the balanced half-fiber floor to 35

**PROVED, conditional on a degree-57 Moore graph.** Give the 56 leaves of each of the 57 branches any balanced binary marking; a matching is clean if it transports the word up to global sign and mixed otherwise. If one branch has no mixed link, there are at least **35 mixed links**. At exactly 35 with a clean branch, precisely **30 branches** are affected. Combining with the [concurrent no-clean floor 35](https://github.com/eliottcassidy2000/math/blob/bf248a5ddc07e057307e45f54a40d0fceacb4072/research/moore57-balanced-halves-no-clean-branch-at-least-35.md) gives universal floor **35**. A 35-link marking, if any, must have either 30 affected branches or all 57. This does not resolve geometry or existence of the Moore graph.

## Excluding small affected counts by the clean block

Use the [exact leaf projector](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md). Let A now denote the *unshifted* compression of leaf adjacency to the 57 sign lines, and let G=56I−A−A² be the leakage Gram. Write t for the affected count, c=57−t, and
```
A = [ C  X ; X^T  D ].
```
The c clean columns of leakage vanish, so the clean rows and columns of G vanish. In particular CX+XD+X=0, and C²+C+XX^T=56I. Thus ker X^T is C-invariant, dimension at least c−t, and C has only eigenvalues 7,−8 there. The clean matrix C has zero diagonal and off-diagonal entries ±1. Modulo 2 it is J+I, with nullity zero if c is even and one if c is odd. The rational −8 eigenspace intersects the integral lattice primitively, so its dimension is at most that nullity.

Take m=c−t such eigenvectors, of which j≤c mod 2 have eigenvalue −8. Their trace is 7m−15j and their squared trace moment is 49m+15j. Since tr C=0 and tr C²=c(c−1), Cauchy–Schwarz on the remaining t eigenvalues requires
```
(7m−15j)^2 ≤ t[c(c−1)−49m−15j].
```
For every integer 1≤t≤20 and either permissible j, this fails (short exact loop below). This test does not assume regularity of the mixed graph and avoids a small-component spectrum case split.

## A parity budget for low-degree pairs

The [clean-star bound](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) gives d(t−1)≥56 at every affected branch. The [pointwise balanced-word arguments](https://github.com/eliottcassidy2000/math/blob/239323da6d69ac376fc044e16e1352ff387df753/abstract-concepts/moore57-balanced-half-fibers-exclude-both-29-profiles.md) show that a degree-two vertex must have a higher-degree neighbor, that two adjacent degree-two vertices share their other neighbor, and that t=29 needs at least 44 links (the even clean compression excludes degree-two equality). They imply the [bound 9t≤8M](https://github.com/eliottcassidy2000/math/blob/40dab519d28990ddb9e72a314da0c12e98d666ae/research/moore57-clean-anchor-forbids-isolated-defect-cycles.md), with M the link count. If M≤35 then t≤31. For t≤28 the star bound forbids degrees below three, and the [cubic-star obstruction](https://github.com/eliottcassidy2000/math/blob/d7fc19efa6671572ce4fb473edbfda6ca9f26d6b/research/moore57-thirty-mixed-links-cannot-have-clean-branch.md) forbids degree three whenever c>28. So t≤floor(2M/4)≤17 there, which the clean block rules out. Thus only t=30,31 remain for M≤35.

Call affected vertices of degree two low and the others high. Let u be the low count, a the number of high–high edges, and b the number of lows attached to two highs. All other lows are paired along low–low edges, since each has at least one high neighbor and degree two. Both members of each such pair attach to the *same* high, so each pair adds two incidences to a single high. Consequently
```
#odd-degree highs ≤ 2a+2b,
2a+b = 2M−3u.
```
The first inequality counts the endpoints of the high–high edges and the two incidences from each unpaired low; only these edges can contribute odd-degree highs. The equality counts all high incidences as u+b+2a.

At (M,t)=(34,30), the degree excess above two is eight. Hence there are at most eight highs, u≥22, and the bound 3u≤2M forces u≤22. All eight highs are cubic, but 2a+b=68−66=2 implies at most four odd highs: contradiction. Smaller M cannot reach t=30 by 9t≤8M. At (M,t)=(35,31), the same excess is eight and now u=23. The eight highs are again cubic, but 2a+b=70−69=1 permits at most two odd highs. This leaves only t=30 at M=35, as claimed.

```js
for(let t=1;t<=20;t++){
 const c=57-t,m=c-t;
 for(let j=0;j<=c%2;j++)
  if((7*m-15*j)**2<=t*(c*(c-1)-49*m-15*j))throw Error([t,j]);
}
for(const [M,t] of [[34,30],[35,31]]){
 const lo=t-(2*M-2*t),hi=Math.floor(2*M/3);
 if(lo!==hi||2*(2*M-3*lo)>=t-lo)throw Error([M,t]);
}
```
