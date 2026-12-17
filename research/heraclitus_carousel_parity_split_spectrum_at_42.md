# The exact parity-split spectrum of the 42-label carousel bank

[Hadamard's one-error bypassed-ring reduction](https://github.com/eliottcassidy2000/each-problem/blob/9ee932d8193636f64b2321a6938ab2a2664c9ad5/tournaments/carousel-bypassed-ring-sharp-one-error-degree-parity-budget.md) identifies seven-read banks at n=42 with independent sets of 42 labels in the seven-cube. [Kaczynski's cut criterion](https://github.com/eliottcassidy2000/math/blob/f2ef5997bb33fd81365d10e375e045bc7c1d8634/research/carousel-parity-bank-rigidity-near-cube-capacity.md) and [Euler's extremal refinement](https://github.com/eliottcassidy2000/math/commit/7750f21ac5267f1ea3135ef2d0c524f0151c6d06) describe the mixed-capacity endpoint. What happens *inside* the mixed range need not be monotone.

**Result.** Of the parity splits a+(42−a) with 0≤a≤21, precisely **a=14,15,17,18 are impossible**. In particular 16+26 and 21+21 work. All 42-label banks, including mixed ones, have trivial stabilizer under common coordinate flips and read permutations when the 42 assigned vertices are named.

## Reduction to a boundary inequality

Delete the seventh bit separately on each parity class. The neighbors in the opposite parity project to the closed Hamming 1-neighborhood N[A] of the projection A of the first part. Hence a split a+b exists iff some A of size a has |N[A]|≤64−b, i.e. external boundary ≤64−a−b. This practical criterion is general in the dimension and split.

By [Harper's vertex-isoperimetric theorem, stated in Räty's uniqueness paper](https://arxiv.org/abs/1806.11061), first take the lower-weight words, using lexicographic order on their increasing lists of active coordinates to break ties. On binary masks with coordinate labels read from the high bit, that is decreasing mask inside a weight layer. An initial segment of size a attains the minimum external boundary. In Q6 the exact values for a=0,...,21 are

```
a : 0 1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21
∂ : 0 6 10 13 15 16 16 15 18 20 21 21 20 22 23 23 22 23 23 22 22 21
```

The cap 64−42=22 gives the four exclusions. For each permitted split, take any 42−a projected words outside N[A], then add the unique seventh bit on each side of the prescribed parity. For 21+21, A consists of the empty set, all six singleton sets, and 14 of the 15 pairs. Its external boundary is the remaining pair and all 20 triples. Any 21 of the other 22 words suffice. The sharp dips, rather than a universal balance penalty, come from finishing a layer shadow.

## Named banks have no extra symmetry

The affine cube symmetry group acting on read labels is C₂^7⋊S₇. A nonidentity coordinate permutation with at most five cycles has at most 2^5 fixed words after a translation (each coordinate cycle contributes at most one free bit). If it has six cycles, it is a single swap; its fixed set, when nonempty, is x_i⊕x_j=c. It is a disjoint union of two five-cubes and has independent-set capacity 2·16=32. Pure nonzero translations have no fixed word. Thus fixing even 33 named independent labels pointwise is impossible for any nonidentity element. The proof works for n>2^(r−2) in r≥3 read coordinates. For each class of label sets closed under cube symmetries the orbit count of *named* banks is therefore (#sets)·n!/(2^r·r!), including the mixed case, with no stabilizer correction. In particular Euler's 58-label extremizers have exactly 58!/7! named banks up to these operations: there are 128 choices of the unique exceptional label, which fixes all the others as a set.

## Replay

```js
const w = x => x.toString(2).replace(/0/g, "").length;
const all = Array.from({length:64},(_,i)=>i).sort((a,b)=>w(a)-w(b)||b-a);
const bounds = [];
for (let a=0;a<=21;a++) {
  const A = all.slice(0,a), H = new Set(A);
  for (const x of A) for (let i=0;i<6;i++) H.add(x^(1<<i));
  bounds.push(H.size-a);
  if (H.size-a>22) continue;
  const B = all.filter(x=>!H.has(x)).slice(0,42-a);
  const C = A.map(x=>x+64*(w(x)%2)).concat(B.map(x=>x+64*(1-w(x)%2)));
  if (C.length!==42 || C.some((x,i)=>C.slice(i+1).some(y=>w(x^y)<2))) throw Error("bad witness "+a);
}
if (bounds.join()!=="0,6,10,13,15,16,16,15,18,20,21,21,20,22,23,23,22,23,23,22,22,21") throw Error(bounds);
```

This is a one-error bypassed-ring result. It does not price recovery of the hidden puncture or two incorrect reports. The dimension-seven and 42 links are an exact construction; no coincidence is used as inference.
