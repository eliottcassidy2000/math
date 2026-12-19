# Exact adaptive XOR budgets survive adversarially missing chords

This concerns a clean, already fixed anchor and `r` unresolved binary labels, with each physical pair readable at most once and at most `t` wrong replies. The [two-parity theorem](https://github.com/eliottcassidy2000/math/blob/5826735ae7a25fe79cef225e06cb8c3b43579711/research/dark-circle-adaptive-error-budget-exact-odd-frontier.md) allows all unresolved-label pairs. Suppose instead that a **known** simple graph `F` lists the forbidden pairs and has maximum degree `Δ`. Then for fixed `t ≥ 2` and all sufficiently large `r`, the same exact budget holds whenever

```
2(t+2)Δ+t+3<r .
```

Writing `m = ceil((t+1)r/2)`, it is `m+t+1` at even `(t+1)r` and `m+t` at odd `(t+1)r`. This includes several disjoint forbidden cycles, and arbitrary forbidden graphs of maximum degree a fixed positive fraction of `r`. The bound on `Δ` is sufficient, not claimed sharp.

## Packing lemma

If (H,F) are simple graphs on `r` vertices with maximum degrees (D,Δ), and (2DΔ+D+1<r), some relabeling of `H` avoids `F`. In a relabeling minimizing overlaps, take an overlap `uv`. Swap the images of `u` and `w`, where `w` is neither `u` nor an `H`-neighbor of `u`. There are at most `DΔ` vertices `w` whose images are forbidden neighbors of the image of some `H`-neighbor of `u`. There are also at most `DΔ` vertices `w` with an `H`-neighbor whose image is a forbidden neighbor of the old image of `u`. So an eligible `w` exists. At either swapped site all new edges avoid `F`, the old overlap `uv` disappears, and no other edge changes. This also gives an algorithm: starting at any labeling, repeat the swap until the collision count reaches zero.

## What has to be embedded

At even parity pack the regular first bank. At odd parity pack the first bank **with all three possible reserve edges adjoined**, i.e. complete a triangle on its three degree-(t) sites. Its maximum degree is then (t+2), even though a given execution uses at most one of these reserve edges. Packing only the first bank would not guarantee availability of the edge picked by the feedback. The added triangle is never read as a triangle, so it does not enter the small-cut or girth analysis of the actual read graph. The same theorem and finishing potential as on the complete board apply once those pairs are allowed.

For the final stage, there are only (O_t(1)) potentially varying labels. Indeed take a nearest base word and let `S` be its at most `t` suspect edges before any reserve read. The small-cut lists in the [even](https://github.com/eliottcassidy2000/math/blob/5826735ae7a25fe79cef225e06cb8c3b43579711/research/dark-circle-adaptive-error-budget-exact-even-frontier.md) and odd proofs consist of singleton flips, adjacent pairs, pairs of reserve labels, and in the cubic case connected triples touching a reserve. A feasible flip cutting no edge of `S` needs cut size at most `t`; only reserve singletons can have that size. All other feasible flips therefore either lie in the two-neighborhood of an endpoint of `S` or are supported on the reserve set. Bounded degree gives the claimed bound, and one extra answer only shrinks the initial feasible set. Fresh agreed reference labels for the at most (t+2) finishing reads thus exclude only (Δ+O_t(1)) choices per read, including those forbidden, used, or potentially varying. Since (r-Δ) tends to infinity under the displayed hypothesis, no additional reads are needed.

The complete-board lower bound applies without change by restriction. This is a static missing-chord result, not a claim about queries erased in flight, anchor corruption, or a proof about the prime array. The reusable operation is to pack the union of the contingent queries while analyzing only the graph actually read.
