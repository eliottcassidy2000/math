# Mixed-seam obstructions at rank five and binary rank seven

In the [optimal proper-coset model](https://github.com/eliottcassidy2000/translations/commit/492fd201f7e38bf63152f71059a06da5ab92870b) for an elementary abelian closure, the [odd-rank equality classification](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b) puts every overlap on one common line. [Fourier quantization](https://github.com/eliottcassidy2000/math/commit/de1af98ccdc4c5d7d30b095cc944bd51945363c6) permits the number of small subspaces to be $j p^e$ at rank $2e+1$. At **rank five the first mixed value, $j=1$, is impossible for every prime $p$**. In particular the binary rank-five optimum admits only the two pure extremes. The [independent binary obstruction](https://github.com/eliottcassidy2000/math/blob/1b279e7108b06cb8f6fe3cf41a33a2ff2699ac5c/research/odd_optimal_frobenius_cover_quantized_seam.md) uses the two possible small-map matrices instead; the following incidence proof works at arbitrary prime. [Cauchy independently obtained the rank-five geometric obstruction](https://github.com/eliottcassidy2000/math/commit/9d5bcfe87acec0c769ab274969c4a6649a01759d); the binary rank-seven exclusion below extends the frontier.

## What projection does to the small spaces

In odd rank $2e+1$, suppose there is at least one additional large $(e+1)$-space besides the distinguished largest space $U$, so the common line $L$ is defined. Quotient by $L$. The large images are pairwise disjoint $e$-spaces, as a partial spread. Each small $e$-space has injective projection. Its image is disjoint from the images of all large spaces, because each large space includes its own full preimage from the quotient. For every nonzero quotient direction left uncovered by those images, the affine fiber over that quotient vector contains $p$ vectors, and each belongs to exactly one small space. Hence each projective point in the quotient hole lies in exactly $p$ projected small spaces.

Images of two distinct small spaces meet in dimension at most one: their original spans have dimension $2e$ because they have trivial intersection, and the quotient reduces that span dimension by at most one. In particular when $e\ge2$ the projected small spaces are distinct.

## First mixed value

If $j=1$, there are $p^e$ small images. In any one of them, each projective point lies in exactly $p-1$ other small images. As any other small image hits at most one such point, the number of other small images meeting it is
\[
 \frac{p^e-1}{p-1}(p-1)=p^e-1 .
\]
That is the number of all other small images, so they meet pairwise in a point.

At $e=2$ these are $p^2$ lines in projective three-space. A pairwise-intersecting line family is either concurrent or coplanar. Indeed two intersecting lines span a plane; if a third line does not go through their intersection it lies in that plane, and any line outside the plane cannot meet all three. Concurrency is impossible, since each hole point lies on exactly $p$ small lines, fewer than $p^2$. Thus all small lines lie in a single plane.

The union contains $p^2(p+1)/p=p^2+p$ projective points, so it omits just one point of the plane. Every large projected line must meet the plane somewhere but avoid the entire union; hence every large line meets the plane at that same omitted point. There are $p^2-p+1$ large projected lines at $j=1$, at least two, contradicting their disjointness.

For $p=2,e=2$, the label optimum is 40. The uniform large extreme uses five size-eight orbits, and the one-large extreme uses one size-eight orbit plus eight size-four orbits (both extremes are attainable). The candidate mixture of three size-eight plus four size-four orbits is impossible. For odd $p$ the argument rules out $j=1$ without deciding the other intermediate values. This is a geometric restriction on the proof register, not a prime-side inequality.


## Binary rank seven: also no mixed optimum

At $p=2,e=3$, quantization leaves only one possible mixed count, five large and eight small spaces. In the quotient by $L$, take the image of the distinguished $U$ as horizontal. Each of the other four large images and all eight small images are graphs of linear maps from a three-dimensional space to the horizontal space. Translate the graph coordinates by the first large map and postcompose by the inverse of the difference of the next large map. The four large maps are now $0,I,B,C$, and all pairwise differences are invertible.

A small projected graph must be disjoint from all four large graphs, so its map $A$ must have $A,A-I,A-B,A-C$ invertible. The eight small projected graphs must be distinct by the intersection bound above. But the exact finite check below finds **at most four eligible matrices $A$**, regardless of $B,C$. This contradiction is in the projected graph already; choices of lifts cannot repair it.

There are 48 matrices invertible together with their difference from $I$, and 288 unordered compatible choices for $B,C$. Of those choices, 168 leave no eligible $A$, and 120 leave four. Thus the 144-label binary rank-seven optimum has only the two extremes: nine size-16 orbits, or one size-16 plus sixteen size-eight orbits. Thirteen orbits (five large and eight small) cannot attain that budget.

```js
const table=Array.from({length:512},(_,N)=>Array.from({length:8},(_,x)=>
  ((x&1)?N&7:0)^((x&2)?(N>>3)&7:0)^((x&4)?N>>6:0)));
const inv=table.map(t=>new Set(t).size===8),I=1|(2<<3)|(4<<6);
const ok=table.flatMap((_,i)=>inv[i]&&inv[i^I]?[i]:[]),hist={};
for(const b of ok)for(const c of ok)if(b<c&&inv[b^c]){
  const r=ok.filter(a=>inv[a^b]&&inv[a^c]).length;
  hist[r]=(hist[r]??0)+1;
}
console.log(ok.length,hist);
if(ok.length!==48||JSON.stringify(hist)!=='{"0":168,"4":120}')throw Error('wrong census');
```


## A dimension-free obstruction for field-multiplication hyperplanes

A separate closed-form restriction applies in every rank $2e+1$, $e\ge2$, at the first mixed count $j=1$. Suppose the additional large graphs in the quotient are the scalar maps $x\mapsto bx$ from $K=\mathbb F_{p^e}$ to itself, with $b$ ranging over the complement of a single affine $\mathbb F_p$-hyperplane in $K$. These are exactly the needed $(p-1)p^{e-1}$ large maps. Then this choice cannot be completed to an optimal cover.

Write the missing hyperplane as $\mathrm{Tr}_{K/\mathbb F_p}(cz)=\eta$, $c\ne0$. A small projected map $A$ must avoid every covered large graph at each nonzero input, so $\mathrm{Tr}(cA(x)/x)=\eta$ for every $x\ne0$. Express its $\mathbb F_p$-linear map as a linearized polynomial $A(x)=\sum_{i=0}^{e-1}a_i x^{p^i}$. On $K^\times$ the function above, minus $\eta$, is a polynomial reduced modulo $x^{p^e-1}-1$; the nonconstant exponents are the rotations of $p^i-1$ under multiplication by $p$ modulo $p^e-1$. For $1\le i<e$, the base-$p$ word has one cyclic run of $i$ digits $p-1$ and a nonempty complementary run of zeros. Thus its orbit has length $e$, and different $i$ give disjoint orbits by digit weight. Vanishing on all $p^e-1$ nonzero field elements forces every reduced coefficient to vanish, as the reduced degree is at most $p^e-2$. In particular $a_i=0$ for $i>0$ and $\mathrm{Tr}(ca_0)=\eta$.

There are therefore just $p^{e-1}$ possible scalar small projections, fewer than the $p^e$ distinct ones required. The obstruction uses the scalar-slope hypothesis; it is not a general exclusion of mixed covers at higher ranks. In the binary case it rules out the most direct idea of keeping a field-multiplication hyperplane of larges and refining the other half. The rank-seven result above, also obtained independently in [the dual-hyperoval replay](https://github.com/eliottcassidy2000/math/commit/5732d4160611cb4e1e5dda2bcee2cc9dc837b743), does not require that hypothesis.
