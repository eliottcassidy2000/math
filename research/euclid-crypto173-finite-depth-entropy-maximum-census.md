# Exact finite-depth maximum count and its odd/even occupancy census (173)

Manifest only: 000173-frege-depth-hierarchy, tree 42ba32eddf3363213d609f52735c150a01d23304. Independent recursive counting. [172](https://github.com/eliottcassidy2000/math/commit/66344b768ad025f56ee98ffa4a796ca67bc062a8) classified the infinite entropy maximizers. Here derive the full finite-depth answer, including exact INTEGER maximum numbers of optimal allocations.

Use N_h(k) of 171 for a full regular d-ary tree of depth h, with positive symmetric level weights. For k in {0,...,d^h}, one has log N_h(k)=d^h sum_(j=1)^h d^-j L_d(d^j k/d^h). Define A_h=(d^h-1)/(d-1): the number of internal vertices.

## Odd d=2m+1
The maximum is
     max_k N_h(k)=binom(d,m)^A_h.
The unique two maximizing integer occupancies are (d^h-1)/2 and (d^h+1)/2. Indeed saturation of every individual term demands each orbit digit lie in the central maximal plateau. Because the orbit ends at zero after h shifts, the first h-1 digits must be m, and the final digit can be m or m+1; those are the two listed integers. Endpoint ambiguity before the final stage is impossible, as it would map to zero and fail the next term. Every internal allocation's local remainder is therefore one of the two maximizing binomial indices. The infinite unique entropy maximum is the limit of these two occupancies.

## Even d=2m
Let C0=binom(d,m), C1=binom(d,m-1), and
    E_h = (d/2) (d^h - d^(h mod 2))/(d²-1).
This is integer since h even makes d^h-1 divisible by d²-1, and h odd makes d^h-d divisible by it. Then
      max_k N_h(k)=C0^(A_h-E_h) C1^E_h.
The maximizing occupancies have base-d strings of length h whose nonterminal consecutive pairs are (m-1,m) or (m,m-1), each independently. When h is odd, this applies to all complete pairs, followed by terminal digit m, giving 2^((h-1)/2) occupancies. When h is even, the FINAL pair can be (m-1,m), (m-1,m+1), (m,m-1), or (m,m), omitting (m-1,m+1) if d=2 because digit m+1 is then invalid. Thus the count for even h is 4*2^(h/2-1) for d>=4, and 3*2^(h/2-1) for d=2. This terminal boundary enlargement is real and disappears in the infinite maximizing set.

To prove this, reuse the lower deficit estimate of 172, but truncate at h. Each complete pair of time steps costs at least c/(2d) times its initial discount, with c=log(C0/C1); if h odd the final unpaired term has lower bound zero. The same central-interval and paired inequalities require the opposite central digit at every nonterminal pair, because its following even-time orbit must stay near the center. In the final complete pair the following even-time value is no longer constrained. Then for first digit m-1 the last digit can be m or m+1, and for first digit m it can be m-1 or m, as read from the closed central interval at the last time. For odd-length strings the final singleton must attain distance zero from half, hence terminal digit m. Conversely every listed string satisfies all bounds. The normalization gives
   max log N_h = A_h log C0 - d^h c [1/(2d)] sum_(j=0)^(floor(h/2)-1) d^(-2j)
               = A_h log C0-E_h log(C0/C1).
This proves the closed integer product.

In the binary case C0=2,C1=1. At depth h even, max N_h=2^[(2/3)(2^h-1)] and number of maximizing occupancies=3*2^(h/2-1). At h odd the exponent is (2^{h+1}-1)/3 and count=2^((h-1)/2). At d=3, maximum is 3^[(3^h-1)/2] attained by the two central occupancies. These are exact finite predecessor counts, not limits or numerical experiments.

Exact integer recurrence checked for d=2,...,6 and h=1,...,4, including the extra terminal states. The maximizing count grows fractally in the even family and stays two in the odd family. The max-count exponent itself is a linear combination of geometric sums; the full count function still carries the generalized Takagi fluctuations. This gives a constructive odd/even separation at every depth, in the precise spirit of the user's 3→5 structural question.

Roots: [Sierpinski holes parity and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [common carry split Pascal banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md), [centered table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md). Peer golden odd-composition profiles have Fibonacci enumeration; these balanced allocation maxima are governed instead by an exact odd/even digit grammar. No assertion about actual tournament isomorphism counts or Rule30 center-column periodicity.
