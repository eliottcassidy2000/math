# Erdős #40: exact reflected-arm ledger and a square-root-density Fourier blind spot

The target is [Formal Conjectures #40](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean), not the totient slope problem. This is progress on the obstruction, not a proof of #40. For the relationship to strong Erdős–Turán and existing negative results, see [the formal-reduction project](https://github.com/incrediblecrab/erdos-40) and [Cilleruelo–Kiss–Ruzsa–Vinuesa](https://arxiv.org/abs/0911.2870). Read alongside [our two-level ordered-pair cutoff](polygonal_pascal_two_level_pairs_quartic_prime_sign_20261208.md), [49-site primitive-frequency collision](primitive_49_even_graph_square_moore_address_lifts_20261208.md), and [exact Ferrers carry chambers](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md).

## 1. Recover the center, not just the difference

Let A be a finite integer set, r(s) its **ordered** two-sum representation count, and F_s=A∩(s−A) the possible first coordinates. A shape D is a k-element integer set with min D=0 and width h=max D. Define D*=h−D, T_D={a:a+D⊂A}, and n_D=|T_D|. Then, for every k≥1 and H≥0,

\[
\sum_{\substack{|D|=k,\min D=0\\\max D\le H}}
(1_{T_D}*1_{T_{D^*}})(s-\max D)
=\#\{K\subset F_s:|K|=k,\ \max K-\min K\le H\}.
\]

Indeed K=a+D is reflected in its center s/2 to (s−a−h)+D*. This gives an exact bijection, keeping the actual integer center through all carries. Without the width cutoff, sum over s and obtain

\[
\sum_s\binom{r(s)}k
=\sum_D n_Dn_{D^*}
=\sum_D n_D^2-\tfrac12\sum_D(n_D-n_{D^*})^2.
\]

The same equality with width-restricted left side holds for width-restricted sums over shapes. The missing term is a genuine odd-reflection energy, not a cancellation assumption. For k=2 it vanishes identically (every pair shape is self-reflecting). As soon as k≥3 it can carry the whole budget. In particular, r≤R holds iff at level k=R+1 the realized shape support is disjoint from its reflection, with every fixed shape absent. This is also valid for infinite A as a support statement.

## 2. A tournament encoding with a marked center

For b∈A, put L_b={d>0:b−d∈A}, R_b={d>0:b+d∈A}; then M_bc=|L_b∩R_c| obeys r(b+c)=1+M_bc+M_cb. In particular, if r≤R, the diagonal is at most floor((R−1)/2), and the threshold M_bc>(R−1)/2 gives a partial orientation on the anchors b, without opposite arcs. A richer orientation has m-subsets of positive gaps as vertices: put U→V when some anchor has U⊂L_b and V⊂R_b. If 2m+1>R this has no loops or opposite arcs, and each anchor supplies a complete directed rectangle. A reverse pair at anchors b,c aligns directly, giving a marked central representation (b,c) plus m representations on each side at b+c. The key restriction is exact overlap in both crossed arm lists, not their separate sizes. For unrestricted short gaps at most H, the same formulas give the truncated counts around the marked representation.

The earlier Ω(log H) short-gap reuse result does not force a reverse pair. The next useful target is to prove that density forces too many directed rectangles for them all to fit one orientation, or to design a nested gluing which keeps them consistently oriented.

## 3. Exact phaseless counterexample, amplified at square-root density

Take X={0,1,3}, Y={0,4,9}, and write P=X+Y, Q=X+(9−Y). Both sums are direct. The two sets have nine points each in [0,12]:
P={0,1,3,4,5,7,9,10,12}, Q={0,1,3,5,6,8,9,10,12}.
Their exact signed-difference histograms agree: reversal of Y leaves Y−Y invariant, and difference histograms multiply by convolution in a direct sum. Thus the Fourier moduli agree at *every* real frequency, and the quadratic two-sum energies agree. Nevertheless max r_P=7 (at 10), and max r_Q=6 (at 9, 11, 13, 15). Direct pair enumeration certifies both.

Use the same digits independently in k positions, with radix 81. At each position choose P or Q. The 2^k histories have identical full difference histograms. Both sums and signed differences are digit-separable (sums have digits at most 24; signed difference digits lie in [−12,12]). With j positions of type P the maximum ordered representation count is exactly 7^j 6^(k−j). Thus even the ratio of the two extremes grows exponentially. The base 81=9² makes it happen at comparable square-root prefix density: for 81^l≤N<81^(l+1), l<k, the first l unrestricted digits and zero higher digits give at least 9^l points ≤N, whereas at most 9^(l+1) points can lie there. Consequently the count is between sqrt(N)/9 and 9sqrt(N), uniformly in k and in the P/Q choices; translate by 1 for positive rather than nonnegative sets with only a constant change. The finite-stage maxima are not uniformly bounded, so this is not a counterexample to #40. It rules out uniformly comparing the maxima from complete Fourier powers and square-root-order prefix density alone.

The next test is whether the marked arm orientations admit analogous phase trades with *bounded* ordered sum multiplicity over compatible prefixes, or whether the exact center profile gives a quantitative reason they cannot.
