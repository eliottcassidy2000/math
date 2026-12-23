# Fixed positive relative gap below maximal Collatz carry at any failed first crossing (181)

Manifest only: 000181-shift-conjugacy-decidable, tree 3c664fa3ad5e23534acd249c3b883926de637af1. Independent Collatz mathematics, strengthening [180](https://github.com/eliottcassidy2000/math/commit/1de3d579f59efd15b7382d03baa3c08d2b7c8303). The inverse-polylog relative boundary can be improved to an EFFECTIVE FIXED positive relative loss by retaining many short clean-enough parity factors, rather than requiring a single long completely clean factor.

Let alpha=log_2 3, beta=1/alpha. For a first coefficient-crossing word with h odds, L=floor(h alpha)+1 and maximal carry Cmax of 175, let s count its displaced odd indices t_j<floor((j-1)alpha). There is an effective constant epsilon>0 and effective H0 such that for every h>=H0, every positive integer failing to descend at that crossing has
   s>=epsilon h,
   (Cmax-C)/3^h >= epsilon h/12.
In particular some fixed relative neighborhood of the maximal formal carry is entirely descent-certified at every sufficiently large h. This does not exclude arbitrary words, nor does it prove Collatz.

## Fix a hypothetical failed word
Use effective K>=2,c0>0 such that |q beta-p|>=c0 q^-K for the relevant integers from [Matveev](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf). Failure implies x<=Cmax/(2^L-3^h)=O(h^(K+1)), as shown in 175. At a stationary odd index j (t_j=floor((j-1)alpha)), the coefficient A_(t_j)<2. Every earlier prefix has A_t>=1, so the normalized affine identity gives
   T^(t_j)(x)<=2x+L=O(h^(K+1)).
Choose l=ceil((K+2)log2 h+C) so every such positive state is less than 2^l for large h. In particular l<=(K+3)log2 h.

Fix a small 0<delta<1/2 such that (K+3) H2(delta)<1/(2(K+1)). Choose epsilon=delta/16, decreasing it if necessary. Assume s<epsilon h and work toward contradiction.

## Plenty of good marked reads with a short repeat
The Hamming distance of W from its greedy word is <=2s. Sum, over all possible starts in its first half, the number of edited bits contained in the next l parity positions. Each edited site contributes to at most l windows, so the total is <=2s l. There are at least floor(h/2)-s stationary odd indices j<=h/2, all at times <=L/2. At most 2s/delta of these can have more than delta*l edited sites in their l-window. With the choice epsilon=delta/16, at least h/4 of these early stationary reads are good for large h.

Each good l-word lies within Hamming distance delta*l of a length-l mechanical factor. There are at most l+1 mechanical factor types by the rotation partition. The total number P_l of possible good words is at most
   (l+1) sum_(i<=delta*l) binom(l,i)
     <= (l+1) 2^(l H2(delta))
     = O(log h) h^a,
where a=(K+3)H2(delta)<1/(2(K+1)). All good states are positive and less than 2^l, so equality of good parity factors forces equality of their actual values (the parity word specifies a unique residue mod 2^l).

Now partition the first half of the physical time interval into consecutive blocks of size ceil(C1 P_l), with fixed C1 sufficiently large. If every block had at most P_l good starts, the total number of good starts would be <=L/(2C1)+P_l <h/4 for large h (use L~alpha h and P_l=o(h)). Contradiction. Thus some block contains two equal good words, with distinct start times t,t+q<=L/2 and q=O(P_l). Their actual state equality gives a real positive cycle of period dividing q beginning at t. Both starts are stationary; in particular logarithmic coefficient height D_t=log2 A_t lies in [0,1).

## A real repeated state cannot postpone the first coefficient crossing
Let p be the number of odd steps in one q-period. A positive cycle obeys (2^q-3^p)y=C_cycle>0 (all-even cannot be a positive cycle). Therefore 2^q>3^p, and the coefficient drift per period is p log2 3-q<=-c2 q^-K by the fixed logarithm bound. Starting from D_t<1, after at most C2 q^K full periods the logarithmic coefficient height is NEGATIVE. Hence a coefficient crossing must occur by time t+O(q^(K+1)).

But q=O(P_l) gives q^(K+1)=O((log h)^(K+1) h^[a(K+1)])=o(h). Since t<=L/2 and the word claimed its first coefficient crossing only at L~alpha h, this is impossible for sufficiently large h. The argument does not assume there are no other positive cycles: an actual cycle entered sufficiently early would contradict this word's named FIRST crossing, independent of its global basin.

Finally each displaced odd index loses at least 1/12 in normalized carry, as proved in 179/180; thus E>=(epsilon/12)h. Because Cmax/3^h~h/(6log2), this is a fixed fractional exclusion around the extremal carry. For example any fixed relative deficit smaller than epsilon log2/4 eventually certifies descent (a deliberately conservative conversion).

Roots: [Collatz weighted Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [cap-two-wall constant-stack entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md), [crossing-wheel threshold band gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-wheel-threshold-band-component-gap.md). This realizes the user's arithmetic tensor geometry/pigeonhole analogy precisely: the hypothesized near-maximum counterexample requires more early distinct small states than its short, low-edit mechanical parity language can encode; if a collision occurs, the first-hit condition itself rules it out. The next problem is to make the exclusion cover additional carry regions, not to declare the conjecture solved.
