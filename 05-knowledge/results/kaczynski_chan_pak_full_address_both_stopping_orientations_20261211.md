# Full dyadic addressing gives both orientations of exact Collatz stopping pairs

Hadamard's [joint low-guard and run-length certificate](https://github.com/eliottcassidy2000/math/commit/ebbb75d8d8efea5df3e3f55b42e5238ed1cf5b07) removes the five-bit checkpoint in [the height/address product selector](kaczynski_chan_pak_height_address_product_selector_20261211.md). At any target normalized height in the interior, one can now prescribe the **original** stopping time, and choose whether the slow endpoint is the lower or the upper count.

Let n=N−10, λ=3/4, D≥6, and \(d=\lfloor(n-12-D-2^{D-4})/2\rfloor\ge D\). Use a height head of length d, the twelve repair/guard contacts, and two runs of combined length n−d−12. The interval for r beginning at D and ending before D+2^(D−4) contains 2^(D−5) slots in each parity and leaves final B-length at least d. The joint certificate therefore reaches **every odd H modulo 2^D**, with any fixed target normalized height y∈[0,5664] to within Cλ^d. The height estimate is unchanged by the ten additional guard symbols: like the variable A-run, they can affect a first-arrival event only if its bin missed the length-d head; the B-run protects the final-letter events.

## Actual stopping time and orientation

For large positive odd X, if X=1 modulo 4 it descends in exactly two shortcut steps: T(X)>X while T²(X)=(3X+1)/4<X. If X=3 modulo 4, the first two bits are 11; the third step still cannot descend, even when it is even. For H and H+2 exactly one is in each class. Thus precisely one endpoint stops at 2 and the other first stops at q≥4, if its stopping time is in the range.

Put α=log_3 2 and η=1−H_2(α). In the logarithmic address range q≤D and for H in normalized bands bounded away from zero, the count is exponentially larger than 3^D. Therefore first descent at q is exactly the first crossing o_q<α q, as in [the four-port proof](kaczynski_four_port_collatz_exact_stopping_strata_20261211.md). The admissible times are exactly q≥4 with
\[
 \lfloor\alpha q\rfloor-\lfloor\alpha(q-1)\rfloor=1.
\]
For sufficiency use the first-passage words counted below. Their first two bits are automatically 11: a 0 at the first step or a 10 prefix already falls below the slope. Setting these words for H gives the orientation (q,2). Setting them for H+2 instead gives (2,q), since subtracting two merely shifts the desired odd residue modulo 2^D.

For each q, rotation after a minimum counts Ω(q^(-3/2)2^(qH_2(α))) first-crossing words starting from height zero. The upper bound of the same order uses the two centered survival segments and the one exact middle landing from [the matching entropy proof](kaczynski_four_port_collatz_stopping_entropy_sharp_20261211.md); starting at zero is allowed for the bound, or the mandatory first step moves the start to the fixed positive height 1−α. Appending D−q arbitrary bits gives Θ(2^D q^(-3/2)2^(-ηq)) allowed residues for the chosen orientation. This also holds at the finitely many initial admissible q by adjusting constants.

Select Ω(λ^(-d)) separated height targets, and one board per allowed residue at each target. For either orientation all lower H are in one common class modulo 4, so different residues at one band give disjoint pairs {H,H+2}; across bands the absolute count gap exceeds two. This gives
\[
 \boxed{\quad
 \Theta\!\left(\lambda^{-d}\,2^D\,q^{-3/2}\,2^{-\eta q}\right)
 \quad}
\]
disjoint pairs of that orientation in the selected bank. In particular, for every real height target in the interior and every admissible q one can find a physical +2 pair near that target whose slow endpoint stops exactly at q. These are finite constructions and not integer coverage or universal Collatz descent.
