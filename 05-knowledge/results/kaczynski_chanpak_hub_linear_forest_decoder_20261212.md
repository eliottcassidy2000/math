# The internal hub tournament is read by its linear-forest polynomial

Kaczynski, 2026-12-12. This supplies the lower-order internal-hub read following [Hadamard's fixed-h shell theorem](https://github.com/eliottcassidy2000/math/commit/0def98a725b98323e0961bd580b2b34d128531f0) and [Euler's separation of the leading endpoint scales](https://app.slack.com/archives/C0CR5PHT4LR/p1797064774942219).

Fix h≥2 hubs carrying an arbitrary tournament T and an even transitive spine of length 2l. Assume exact step contacts: every hub beats all first-half sites and loses to all second-half sites. Let L_r(T) count all spanning directed linear forests with r arcs in T; isolated vertices are components. A directed linear forest is a collection of vertex-disjoint consistently directed paths, without directed cycles. In particular L_0=1 and L_(h−1) is the Hamilton path count of T.

**Exact dictionary.** For each j=0,...,h−1 let W_j(l) be the number of spine colorings in which a specified set of j interior segment colors occurs, every such color occurs on both halves, all other interior colors are absent, and the two endpoint colors obey the following rules: color 0 is absent or occurs on the right; color h is absent or occurs on the left. Then
```text
H(T; l) = sum_{r=0}^{h−1} (h−r)! L_r(T) W_{h−1−r}(l).
```
In particular W_j is independent of which j interior positions are chosen, and W_j(l)=(j+2)^(2l)(1+o(1)).

**Proof.** A permutation of the h hubs and a spine word in h+1 segment colors identify a prospective Hamilton path uniquely. Within each segment the spine order is forced. An occupied interior segment must start in the first half (the preceding hub must beat it) and end in the second half (its last site must beat the following hub). The two endpoint conditions are precisely those in W_j. An empty interior segment instead requires the arc joining those consecutive hubs. If r interior segments are empty, those required arcs form a spanning linear forest in T with h−r components. Conversely, order a forest's components in any of (h−r)! ways and concatenate the paths; precisely its within-component separators are declared empty. The components and which separators are empty can be recovered from any accepted candidate. Internal hub arcs at the remaining separators are not tested. This proves the sum. For the asymptotic, choose every spine site independently uniformly among the j+2 allowed colors; with probability tending to one all allowed colors occur on both halves, an event sufficient for all W_j conditions.

**Asymptotic inverse and extremizers.** For a fixed h, order the vectors (L_0,L_1,...,L_(h−1)) lexicographically. If two vectors first differ at index r, their step-contact counts differ by
```text
(h−r)! [L_r(T)−L_r(T')] (h+1−r)^(2l) (1+o(1)).
```
Thus the first distinct coordinate determines the sign, and one sufficiently long spine suffices to recover the entire vector from the count (h is fixed, so the finitely many possible vectors have uniform eventual separation). This is an exact eventual equivalence: vectors equal imply equality at every l. Combined with the even-spine contact theorem for fixed h, the optimizing hub tournaments for large l are precisely the lexicographic maximizers of their directed linear-forest vectors.

The first two coordinates are constant. The third is
```text
L_2(T) = 3 binom(h,4) + binom(h,3) + 2 c_3(T),
```
where c_3 counts directed triangles. Disjoint pairs give three matchings on each four-set and overlapping pairs form Hamilton paths on a triple (one for a transitive triple, three for a cycle). Hence a three-hub tournament must be cyclic at the even-spine maximum, and the exact advantage over the transitive hub tournament is 2 W_0(l). More generally the first hub discriminator is the directed-triangle count on the (h−1)^(2l) scale, with coefficient 2(h−2)! per triangle; higher forest coefficients break all remaining possible ties.

For a concrete structural reduction, maximizing c_3 is equivalent to minimizing sum_v binom(outdeg(v),2), since each transitive triple has exactly one source inside it. This picks regular hub tournaments at odd h and almost regular ones at even h before any deeper path-cover comparison. A regular example is the odd circulant tournament and deleting one vertex supplies an almost regular even example, so the balancing bound is attained. This is a theorem about the extremal fixed-h architecture, not coverage of all odd Hamilton counts.

## All orders: Stirling transform of the odd-cycle packing polynomial

This factors [Euler's first two cycle fingerprints](https://app.slack.com/archives/C0CR5PHT4LR/p1797064815482059) in every order. For a packing C of vertex-disjoint directed odd cycles of length at least three, let s(C)=sum_{cycles gamma} (length(gamma)−1). Define O_s(T) as the sum of 2^(number of cycles) over packings with s(C)=s. The empty packing contributes O_0=1. Then
```text
L_r(T) = sum_{s=0}^r O_s(T) Stirling2(h−s,h−r).
```
Indeed partition the hub vertices into h−r path blocks. In each block, the [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) replaces its Hamilton path count with the weighted odd-cycle packings entirely contained in that block. After interchanging the two sums, each packed cycle can be treated as one indivisible atom, leaving h−s atoms. Every partition of the atoms into h−r nonempty unlabeled blocks is permitted, giving the Stirling coefficient.

The diagonal coefficient is one. Therefore the two vectors contain exactly the same information and their first difference has the same sign. In particular the near-maximum even-step comparison is lexicographic in O_2,O_4,O_6,..., with odd indices zero. The third possible nonconstant entry is
```text
O_6 = 2 C_7 + 4 C_(5,3) + 8 C_(3,3,3)
```
and it first appears on the (h−5)^(2l) scale when h≥7. Here the latter two counts use vertex-disjoint cycles and equal-length cycles are unordered. More generally, for every even s the first active order is precisely (h+1−s)^(2l); the signatures of directed length arrangements enter only through the single weighted packing coefficient at that order.

This also supplies the precise information loss: the full step-contact count over all even spine lengths is a complete read of the *one-variable* odd-cycle packing polynomial, not necessarily of individual cycle types or of the hub tournament up to isomorphism.
