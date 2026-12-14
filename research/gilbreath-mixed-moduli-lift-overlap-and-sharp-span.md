# Mixed-modulus comparison charts pay the overlap, not the whole wheel

**Exact free integer lifts.** Build on the [sharp uniform-modulus height theorem](https://github.com/eliottcassidy2000/math/commit/fb39733366b102d119dfb46fb1bd388e6683a6b1). At n raw sites prescribe residues a_i modulo individually chosen M_i, together with every strict comparison sign in the absolute-difference triangle. Put
```
L=lcm_i M_i,     G=lcm_{i<j} gcd(M_i,M_j)
```
(with empty lcm 1), and let b_k be the boustrophedon numbers from e^z(sec z+tan z). There is a positive lift of span at most G(b_(n−1)−1), with largest raw entry at most L+G(b_(n−1)−1). The overlap G keeps exactly the second-largest exponent of each prime among the site moduli. In particular pairwise-coprime site moduli impose no additional span cost: the exact worst-case span stays b_(n−1)−1 no matter how large their product is.

Select residues r_i mod G with r_i≡a_i mod gcd(M_i,G). The uniform-G theorem gives a positive sign realization x_i with those residues and the stated span. For each pair the desired translations a_i−x_i and a_j−x_j agree modulo gcd(M_i,M_j), since that gcd divides G. Generalized CRT now supplies one common translation modulo L. Choose it to put the minimum in 1,…,L. Translation does not alter first differences or any comparisons. When G=1, the alternating monotone chart already requires the unmarked span, giving sharpness.

## A single neighboring overlap has smaller and sometimes exact price

Suppose all pairs are coprime except one pair of neighboring raw sites, whose gcd is g. Start with the unmarked coordinatewise bounded lift. Translate its entire first *difference* row upwards by t∈{0,…,g−1}; subsequent differences and their signs are unchanged. Keeping the original comparison signs between raw neighbors, integrate that modified difference row as a signed walk. The adjacent source pair changes its signed difference by +t or −t, so choose t to meet its congruence mod g. There are no other compatibility conditions. The raw span increases by at most (n−1)t, because the perturbation of any two raw values differs by a sum of at most n−1 signed copies of t. A final common translation meets the site residues as before. Thus the span cap is
```
b_(n−1)−1 + (n−1)(g−1).
```
This is sharp if that one overlapping pair is at either end of the row. Choose the alternating-direction extremal chart, oriented so the first difference belonging to the marked pair is the *minimum* of its row. Give those two sites equal residues mod g. Then their positive first difference is divisible by g and at least g. Relative to the sharp unmarked first-difference row, every coordinate is now at least g−1 larger: integrate the same extremal lower-row bounds starting at g rather than 1. The raw row is monotone, so its span is their sum, proving the lower bound.

The construction also applies to a non-neighboring isolated overlap if the sum of the signed steps between the two marked ends is invertible modulo g: that signed sum is the coefficient of the uniform first-difference shift. The end-pair sharpness claim is limited to the adjacent case. These are congruence and chart results, not prime realizations or an online bound.
