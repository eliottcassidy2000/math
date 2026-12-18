# Exact integer moments bar short merged wheel aliases

Let A,B be two integer multisets with the same residue histogram mod m, equal moments through degree r≥1, and equal cardinality. Let D be the diameter of their combined support. If D<2m and A≠B, after cancelling common entries each side has at least **2r** entries. In particular, a nontrivial *ideal* moment pair of k≥3 entries per side with moments through k−1 has D≥2m. This involves a single merged residue histogram, not just separate prime histograms.

**Proof.** Cancel common entries and match each remaining entry to an entry of B in its residue class. The matched steps are all +m or −m, since D<2m. Equality of sums forces an equal number s of each. Let L₊ be the list of lower endpoints for the +m matches, and L₋ the lower endpoints for the −m matches. Exactly,
```
sum_{b∈B} exp(bt) − sum_{a∈A} exp(at)
 = (exp(mt)−1) [sum_{z∈L₊} exp(zt) − sum_{z∈L₋} exp(zt)].
```
The left vanishes to order ≥r+1; the bracket therefore vanishes to order ≥r. The lower lists have equal moments through r−1 and both have s entries. If s≤r−1, Newton identities force L₊=L₋, making A=B, a contradiction. Therefore s≥r. This works with repeated sites as multisets. The argument is independent of any prime realization or difference triangle.

**Application.** With Gilbreath endpoint pins at 0,1,6,7 in the index list, the span is at least four more than the diameter of the four free offsets. Therefore a nontrivial width-seven collision with matching moments through degree three and a *common* histogram modulo 3·5·7 has span at least **214**, before any strict-sign or admissibility tests. The same obstruction applies to all ideal width w≥6 with the analogous pins.

For the first [span-150 admissible minimizer](https://github.com/eliottcassidy2000/math/commit/7a7882e7581d93cd3d2346a8269cd3af95e70183), the quartic polynomial constant difference has magnitude 514080. Every matching modulus must divide it. Enumerating its divisors and comparing the free quartet histograms gives exactly 1, 2, 3, 4, 5, 6, 7, 12, 17. The four [span-113 strict minimizers](https://github.com/eliottcassidy2000/math/commit/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767) have magnitude 10080 and the complete modulus set 1, 2, 3, 4, 5, 7. For the latter two normalized representatives this can be reproduced by testing the divisors of the displayed constants, since every residue-preserving bijection preserves the product.

This gives an arithmetic complement to [the branchwise split tree](https://github.com/eliottcassidy2000/math/commit/a9c6db1deb4e98d714469692ebf4f2fd17dff840): a single shared CRT matching can only fit if it has enough layers to hide the missing polynomial coefficient. Separate prime matchings can pass much sooner.
