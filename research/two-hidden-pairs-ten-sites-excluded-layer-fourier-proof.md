# Ten-site optimal cut banks: the forbidden layer proves rigidity

This gives a rank-free proof of the [ten-site rigidity theorem](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md), continuing the [nine-site Fourier proof](https://github.com/eliottcassidy2000/math/blob/a6fba45c232dd8520f643c4c43e0fa33ce7f658d/research/two-hidden-pairs-nine-sites-fourier-rigidity-and-puncturing.md). The unexpectedly forbidden size-four cuts are exactly where the short proof gets its extra equations.

Subtract the symmetric optimal ten-site bank, scaled to the same mass, from any exact attainer. The difference u vanishes on the trivial cut, singleton cuts, and all size-four cuts, by the strict slack in the dual bound. It pairs to zero with all labeled separating rows in the three binding families. Write Z(A) for the Fourier coefficients of u on cuts modulo complement; the character labels A are the even subsets.

1. For disjoint edges a,h, the touching shared-edge family reads (1+χ_a)(1−χ_h)/4. Applying it in both orders shows Z(a)=Z(h), and then implies Z(w)=Z(0) for every four-set w. All edge coefficients agree because any two edges have a third disjoint from both.
2. The partner swap on w with edge h inside w reads (1+χ_w)(1−χ_h)/4 and forces the common edge coefficient to be Z(0).
3. The shared-edge family with disjoint remaining edges reads (1+χ_a)(1−χ_(b+c))/4, for disjoint a,b,c. It forces every six-set coefficient to be Z(0).

Subtract the Fourier constant Z(0). The residual spectrum has the 45 coefficients d_ij at weight eight (indexed by omitted pair ij) and one coefficient t at weight ten. At any nonempty cut S, where the Fourier constant has zero inverse, its inverse is proportional to

    (-1)^|S| [ t + sum_ij d_ij (-1)^|S∩{i,j}| ].

Write D=sum_ij d_ij, B=t+D, and r_i=sum_(j≠i) d_ij. A singleton forces B−2r_i=0, so r_i=B/2 for every i. Summing over i yields D=5B/2. A size-four cut S forces B−2 sum_(i∈S) r_i+4 sum_(ij⊂S) d_ij=0, so its internal sum is 3B/4. Sum this relation over all 210 four-sets. Every edge occurs 28 times, giving 28(5B/2)=210(3B/4), hence B=0. Thus all degrees and four-set internal sums vanish.

Now fix an edge e and sum the internal-sum equations over the 28 four-sets containing e. The edge itself counts 28 times, edges touching it once at an endpoint count 7 times each, and edges disjoint from it count once. Zero degrees give total weight −2d_e on touching edges, and zero total weight gives d_e on disjoint edges. The sum is (28−14+1)d_e=15d_e, so d_e=0. Also t=0. The original transform was constant and thus supported at the trivial cut on inversion; u vanishes there too. This proves exact rigidity and hence the divisibility of the minimum exact-attainment length by 954, without a rank calculation.

The general pattern is that the three common comparison types pin the spectrum through weight six. Above that order, the cut sizes excluded by the dual constrain its inverse. At nine sites those constraints act on omitted vertices; at ten they act on omitted pairs, with the size-four constraints essential to this method.
