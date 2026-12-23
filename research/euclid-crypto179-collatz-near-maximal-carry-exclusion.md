# A growing Hamming neighborhood of the maximal Collatz carry certifies descent (179)

Manifest only: 000179-braid-conjugacy-polynomial-time, tree 61be737d2d9be3e78c2b8d49a3477e188b40e27e. Independent Collatz theorem. [175](https://github.com/eliottcassidy2000/math/commit/b691f8e51e5fe50dcadece37cb521442b2b865e9) computed the exact maximal carry at a first coefficient crossing. [177](https://github.com/eliottcassidy2000/math/commit/bb00c0d47c5a54f47c44dd40fc964135861cdf65) gave the mechanical factor height barrier. Now extend the descent exclusion from ONE extreme word to a growing ball of nonmechanical words, and derive a strict normalized carry-defect requirement for any failure.

Use alpha=log_2 3, beta=1/alpha, and a fixed effective exponent K>=2 such that |q beta-p|>=c q^-K for integers q>0,p near q beta, from [Matveev](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf). A first coefficient-crossing word has h odds and L=floor(h alpha)+1. Write W* for its unique maximal-carry word, odd addresses floor((j-1)alpha), and k=Hamming(W,W*).

There exist effective constants c1,c2>0,H0 such that for every h>=H0, if some positive x following W FAILS to descend at its first coefficient crossing, then
    k >= c1 h^(1/(K+2)),
    C_max-C(W) >= c2 3^h h^(1/(K+2)).
In particular the entire Hamming ball k=o(h^(1/(K+2))) and the entire carry-neighborhood C_max-C=o(3^h h^(1/(K+2))) are eventually certified to descend for every positive seed realizing their words. This is still a restricted family; generic first-crossing words can lie well outside it.

## Proof: local clean piece of a perturbed mechanical prefix
Failure implies x<=C(W)/(2^L-3^h)<=B_h=O(h^(K+1)) by 175 and the fixed logarithm bound. In its first L-1 bits, W differs from the infinite greedy mechanical word at at most k addresses. Therefore a clean contiguous mechanical block of length
    M >= (L-1-k)/(k+1)
exists. Any factor of the mechanical word has odd-count discrepancy <=1. Any segment of W differs from the matching mechanical segment in at most k bits, hence all its multiplicative coefficients are <=3^(k+1) (the final bit possibly adds one more harmless constant). The affine formula gives every orbit value y before that clean block the bound
    y <= C 3^(k+1)(x+L).
Thus log(y+M+2)=O(k+log h).

The mechanical-prefix argument of 177 works for a factor with ANY intercept, not only the initial upper mechanical word. Its first l+2 length-l subfactors repeat, and if l=ceil(log2(C(y+M)+1)), agreement of parity residues forces equal actual states; periodicity then allows at most O(l^(K+1)) balanced bits by the lower bound on q beta-p. Consequently
    M <= C'(log(y+M+2))^(K+1)
      <= C''(k+log h)^(K+1).
Combining with the lower bound gives h=O((k+1)(k+log h)^(K+1)+k). For large h, this is incompatible with k below a sufficiently small constant times h^(1/(K+2)): if k<=log h the RHS is polylogarithmic, otherwise it is O(k^(K+2)). This proves the first claimed inequality.

## Exact conversion to carry defect
Let d_j=floor((j-1)alpha)-t_j>=0 be the backward displacement of the jth odd address. Then
  (Cmax-C)/3^h = (1/3) sum_j 2^-{(j-1)alpha} (1-2^-d_j).
Every nonzero displacement contributes at least 1/12 because 2^-fraction>=1/2 and (1-2^-d_j)>=1/2. At least k/2 positions in the odd-address lists differ: changing one listed odd address can change at most two bits. Therefore (Cmax-C)/3^h>=k/24. The claimed strict defect follows.

The failure threshold is consequently STRICTLY below the formal sharp envelope by an explicit asymptotic order:
   x <= B_h - c2 h^(1/(K+2))/(2^(1-{h alpha})-1).
The singular rotation phase multiplies both the old envelope and the new exclusion; what actually matters is the structurally admissible missing-carry sum.

Roots: [Collatz weighted Ferrers descent certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [centered table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [carry-odds entropy and disclosure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-odds-entropy-and-equivariant-disclosure.md). Peer signed long-join research retains actual modular paths; the Hamming defect here forces a genuinely repeated state or high initial value, and excludes the weak boundary cone using exact arithmetic. No claim that every first coefficient crossing or the full Collatz conjecture follows.
