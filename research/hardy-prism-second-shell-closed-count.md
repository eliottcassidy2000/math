# The second prism shell has exactly 2nd words

In the [cyclic prism insertion](https://github.com/eliottcassidy2000/math/blob/e3114cba6b6601c896263f0fbe9d2b65db65410e/research/hadamard-bsd-prism-local-weight-spectrum.md), let G be the (d−1)-regular bipartite graph on two n-sets, with cyclic matching offsets 0 through d−2. Take n≥d≥4. After the old bank has been decoded, the insertion code is the cut code of G □ K₂. Its first two positive weights and multiplicities are
```
weight        d       2d−2
multiplicity  4n      2nd
```
In particular, there are no intervening weights. [Parmenides's second-shell decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md) reduces its count to twice the number of base edges plus the number of unoriented base minimum cuts. The new step here evaluates the latter exactly for the canonical cyclic base.

## The base has only singleton minimum cuts

Write r=d−1. A shore of a cut in G selects index sets A,B in ℤ/n. Its cut size is Σ_{j=0}^{r−1} |(A+j) △ B|. Each summand has the same parity, namely |A|+|B| mod 2. We analyze a cut of size r (the minimum, by the transitive cut lemma, or by pairing adjacent matching shifts into spanning cycles and using the first three for odd r).

If A or B is empty or full, size r means an isolated vertex up to complementation. Otherwise:

- If the summands are odd, every one is 1. By complementing both sets, assume |A|=|B|+1. Then B lies in A∩(A+1)∩(A+2). A proper cyclic A of size ≥2 loses at least two elements in this triple intersection: if it has at least two runs, it already loses that many in A∩(A+1). If it has one run, the two leading elements are missing from the triple intersection (including when the complementary gap has length one). This contradicts |B|=|A|−1.
- If the summands are even, r is even, hence r≥4. Every successive matched pair of shifts is an alternating spanning cycle. Each contributes at least two crossings, so each contributes exactly two, split as 0 and 2. A zero at shift j implies B=A+j. Its adjacent mate gives |A△(A+1)|=2, so A is one proper interval. But another pair gives a second distinct zero shift, which would preserve A by a nonidentity rotation. An interval has a unique leading endpoint, so this is impossible.

Thus the base has exactly 2n unoriented minimum cuts. The argument uses the consecutive offsets, not just regularity or edge connectivity.

## From the base to the prism

For prism layers S,T, the cost is δ_G(S)+δ_G(T)+|S△T|. Two partial layers cost at least 2r, with equality only if S=T is a minimum cut. Two trivial layers give zero or 2n>2r. For one partial layer, complement to make the trivial layer empty and put t equal to the size of the partial layer. If the cost is ≤2r then t≤r. A singleton gives d. A pair gives 2r exactly when adjacent. For 3≤t≤r, bipartiteness gives at most floor(t²/4) internal edges, so the cost is at least (r+1)t−2 floor(t²/4)>2r. To see strictness, the concave lower bound (r+1)t−t²/2 exceeds 2r at both endpoints 3 and r for r≥3.

There are 4n singleton cuts in the prism. The second weight comes from 2|E(G)| adjacent pairs in a single named layer, plus 2n matching singleton cuts in both layers. Since |E(G)|=nr, their sum is 2nd. This immediately gives the exact number of erasure sets of sizes d and 2d−2 whose support is *itself* the support of a discrepancy. At size 2d−2 it is not the count of all failing erasure sets: supersets of the minimum words must also be included for that question.

## Exact replay

The search checks all possibilities for 4≤d≤n≤8; it discards only a layer whose horizontal cost alone already exceeds the target 2d−2. This is an insertion-block result with the old reads exact, not a weight spectrum for the full comparison code or any arithmetic height result.

```js
const ans=[];for(let n=4;n<=8;n++)for(let d=4;d<=n;d++){
 let c1=0,c2=0,between=0;
 const r=d-1,N=1<<n,H=N*N,PC=new Uint8Array(H);for(let x=1;x<H;x++)PC[x]=PC[x>>1]+(x&1);
 const G=new Uint8Array(H),low=[];
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){let z=a,w=0;for(let j=0;j<r;j++){w+=PC[z^b];z=((z<<1)&(N-1))|(z>>(n-1));}
 const x=a*N+b;G[x]=w;if(w<=2*r)low.push(x);if(a<N/2&&w===r)c1++;}
 for(let s of low)if(s<H/2)for(let t of low){const w=G[s]+G[t]+PC[s^t];if(w===2*r)c2++;if(w>d&&w<2*r)between++;}
 if(c1!==2*n||c2!==2*n*d||between)throw Error([n,d,c1,c2,between]);ans.push([n,d,c1,c2]);
}console.log(ans);
```

## Exact finite erasure-failure counts

There are M=2nd readings. For d≤e<2d−2, the number of failing e-erasure sets is exactly 4n·binom(M−d,e−d). At e=2d−2 add exactly 2nd to that formula. Indeed, for a cut code failure means containing a nonzero cut support. Below the second shell it must contain a singleton star. Different stars share at most one edge, hence their union has size at least 2d−1 and cannot fit in this budget. A cut of size 2d−2 cannot contain a star either: XOR with that star would be a nonzero codeword of weight d−2, contradicting minimum distance. Thus the two terms count disjoint events, with no double count. For n=d=4 there are 32 readings; exactly 6,080 out of binom(32,6)=906,192 six-erasure patterns fail. The old bank is assumed exact throughout.

At e=2d−1, using [Littlewood's proof that there is no word of that weight](https://github.com/eliottcassidy2000/math/blob/918351e4249397170af408a0f36f3086b1c9da76/research/bsd-cyclic-prism-first-three-cut-weights.md), the failure count is
```
4n·binom(M−d,d−1) + M(M−2d+2) − 2M,   M=2nd.
```
Two star events overlap exactly for an adjacent vertex pair and its star union: this subtracts M, and no triple of stars fits because 3d−3>2d−1. Two different second-shell supports cannot fit in the same erasure set, since their XOR would have weight at most two. If a star and a second-shell support coexist, their intersection must have size d−1 (size d would contradict distance); the XOR is therefore a second star, adjacent to the first because their union has size 2d−1. Conversely each adjacent pair has its XOR of weight 2d−2. So the star-event union and the second-shell-event union overlap in exactly M erasure patterns. At n=d=4 the count is 53,184 seven-erasure patterns. Credit: Littlewood independently gives the same second-shell coefficient, plus the further shell at 2d.
