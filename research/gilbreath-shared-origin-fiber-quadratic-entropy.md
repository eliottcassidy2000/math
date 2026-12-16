# A shared-origin fiber can have quadratic prefix entropy

[Endpoint-neutral pairs](https://github.com/eliottcassidy2000/math/blob/ba08550a3d4702e5b115c9a9e422cb5b99dbf444/research/gilbreath-shared-origin-rejoining-pair-branching.md) and [Ramanujan's recombining diamonds](https://github.com/eliottcassidy2000/math/blob/7fae4d2c17d452a83af037dd5496ab5e7b52e87a/research/ramanujan-gilbreath-shared-origin-recombining-diamonds.md) gave polynomially many choices in each pair, with a polynomial tracking deficit. Dropping the latter restriction gives a strictly higher entropy order, without relaxing the shared wheel constraint.

**Theorem.** For every fixed compatible width and ratio in the full/alternating model, every prescribed mask itinerary, and every normalized limit L strictly above that itinerary's least limit, there is a shared-omission family with that exact L and itinerary whose length-n prefix count N_n satisfies log N_n=Θ(n²). More precisely some η>0 gives log N_n≥η n²/4−O(n), even though the union of its physical addresses through that depth is only O(exp(η n)). All marks track L·2^j with deficit O(exp(a j)) for some a<log 2.

To see this, choose M_j=ceil(exp(ηj)) alternatives at each pair beginning at j. Because all of the pair's alternatives rejoin, the total number of new addresses is at most 2b M_j regardless of the number of past histories. A monotonically increasing cutoff z_j=C exp(ηj) covers the union size by a geometric sum, with C chosen uniformly for the fixed width and η. The finite starting prefix has O(j) addresses and can be included by increasing C. Activate all new primes before building the pair and keep the same omission bank over all options exactly as in the polynomial-band argument.

The CRT and fundamental-lemma interval bounds in that argument have a fixed power A of z, chosen large enough for the baseline variables and the balanced perturbation. Using M_j disjoint intervals in the perturbation parameter costs O(M_j z_j^A)=O(exp((A+1)ηj)), and each provides a distinct allowed perturbation. Integer end-to-end equality and all small-wheel checks are unchanged. Pick a>0 with a<log(8/5), then choose η so small that (A+1)η<a. The reserve band
```
[L·2^j − (5/4)exp(a j),  L·2^j − exp(a j)]
```
dominates all of those windows. Its next lower edge remains above twice its current upper edge, since (5/4)exp(a)<2. Thus it ensures the local hits across choices and the exact limit, despite the larger tracking error. Start with a sufficiently long prefix of a minimizer as before.

Taking logarithms and summing ηj over every other block gives ηn²/4−O(n). The matching order upper bound is elementary: every individual positive integer mark of index j is at most L·2^j, since normalized marks increase to L. Even ignoring admissibility and hits, the product of those upper bounds contributes only exp(O(n²)). No optimal quadratic coefficient for common-origin fibers is asserted. By contrast [the individual-fiber entropy theorem](https://github.com/eliottcassidy2000/math/blob/64e5575740e77aaeac2e275f6d2d874b8609662c/research/gilbreath-doubling-train-fiber-entropy-and-endpoint-collapse.md) tracks the leading coefficient without requiring a common union.

The shared wheel is still just a property of the synthetic union. Neither these branches nor their constituent gap sequences are shown to exist among actual consecutive primes.
