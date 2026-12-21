# 1,739 depth-six Moore ties via independent path endpoints

A conditional improvement from 1754 to **1739 positive-distance ties at dyadic depth six**, nine above the unrestricted optimum 1730, for the farther endpoint of Moore-57. Combine [Shannon's seventh moment](https://github.com/eliottcassidy2000/math/blob/a3a848935a4d44d63f6c58b891ac3b477e0da648/research/shannon-moore-seventh-moment-1754-ties.md) with a different reparenting rule: do not match every pin to its own exterior leaf. Cover the retained pins by paths and hang only one exterior child off the end of each path. A minimum path cover has independent endpoints across paths; this gives *extra spectral slack* in the matching estimate.

## 1. Ten exterior shores with no hidden negative modes

Use exactly Shannon's repeat-aware seventh-moment numerator with b=10 exterior shores instead of 16, and polynomial

    q(x)=1000x³+440x²−14513x−2188,
    f(x)=(7−x)q(x)².

The coefficient of x^7 is negative, the coefficient of x^6 positive. Thus the same lower seventh and upper sixth moments are valid. The exact mean ratio is at most
    2546207533928591089603200 / 2735174238255341724441600 <1.
There is therefore a ten-shore set with zero supported −8 modes. Its contrast space has dimension550 and the full +7 leaf-contrast space has dimension1672. By the complementary dimension identity the pruning bank S of 47 shores needs exactly 1122 identifying pins. Choose any basis of coordinate functionals on the supported +7 modes, keep those pin labels and delete the other 1510 leaves of S.

The exact arithmetic is Shannon's linked code with b=10 and q=[-2188,-14513,440,1000], replacing the last conditional by num/(15*v*v*den)==0. The positive sixth coefficient ensures no change in the direction of the moment inequality.

## 2. Minimum path cover, rather than individual-pin matching

In the graph induced by the 1122 pins, take a path cover of minimum number of disjoint paths (singletons allowed). No two endpoints of different paths are adjacent, since otherwise reversing one path if necessary and joining them would reduce the number. Choose one endpoint per path to be its outside-child port. These chosen endpoints are simultaneously independent in the ambient graph. Their number is at most the Hoffman coclique bound400, but the following matching inequality applies to every independent set without using that bound.

Leave one full exterior shore reserved and let the other nine exterior shores be the available child labels. Write t=47 for the pruning shores and j=9 for the child shores. For any subset U of chosen endpoints, s=|U|, let a_i be its count in pruning shore i. Let x be its indicator on the full leaf graph, m the vector constant a_i/56 on shore i, and z=x-m. The full leaf contrast operator M+I/2 is exactly norm 15/2 (its eigenvalues are ±15/2), so

    ||(M+I/2)z||² = (225/4)||z||² <= (225/4)(s-s²/(56t)).

On any endpoint coordinate v∈U in shore i, independence gives (Mx)_v=0. Thus the same transformed vector has value

    1/2 − s/56 + a_i/112.

Since a_i<=56, for s>=56 its absolute value is at least s/56−1. These endpoint contributions cannot also be spent on the exterior child register. On the j child shores the expected degree is s/56, and their centered fluctuations are the corresponding coordinates of (M+I/2)z. Hence

    sum_(child labels w) deg_U(w)²
       <= j s²/56 + (225/4)(s-s²/(56t))
          − s (max(s/56−1,0))².

The total degree into the j child shores is j s. Cauchy-Schwarz gives

    |N(U)| >= j² s / D(s/56),
    D(x)=225/4 +(j-(225/4)/t)x−max(x−1,0)².

With j=9,t=47 put c=j−225/(4t)=1467/188. For x<=1 the denominator is at most225/4+c<81. For x>=1 its maximum is225/4+c+c²/4<81 (exact rational check). Thus |N(U)|>=s for every subset of the independent endpoint ports. Hall supplies distinct outside children, no extra pins, and leaves the reserved shore untouched.

## 3. Reparent paths, preserving all rank and cut constraints

Attach each pin path to the original center of one endpoint (the endpoint opposite the chosen child port). Detach every other pin of the path from its original center and connect along the path edges. Attach the matched exterior leaf to the child-port endpoint, detaching it from its original center. For a singleton just attach the leaf to it. All centers retain their root edges; other leaves stay attached unless used as children. This is a tree on exactly the same retained vertex set as the basis-pruning construction. No edges are added beyond the necessary reparenting.

The projection-rank argument is unchanged: the deleted coordinate columns under the −8 projector are independent, and every allowed −8 flow vanishes at **all** pins because it is orthogonal to the +7 modes supported on S and vanishes on removed leaves; the pin evaluations identify those modes. Thus every pin edge cut in its attached path has exactly one outside child and otherwise only zero-flow pins. Its cut functional equals that exterior child's singleton test. As in the cited cut argument, a singleton outside leaf cannot be masked by removed coefficients: the root row of (7I−A) would read zero and its own center row −1, inconsistent with a constant vector.

Every selected-center or nonreserved outside-center cut has root row −1 and row zero at the untouched reserve center, since no reserve child was reparented and no pin is a neighbor of the reserve center. The reserve-center cut is its original full branch; its root row is −1 and any other exterior-center row zero. Thus none of the retained cuts vanishes identically on the allowed −8 flow. Choose a generic rational flow making them all nonzero and use its absolute weights to sum the positive-distance depth-six ties for adjacent projector relations of mass63. Tree differences span the same +7 relation space as in Gauss's pruning proof; the rank and nonzero-cut properties do not depend on which spanning tree on the retained vertices was chosen.

The count is therefore

    3249−47*56+1122=1739.

No assumption of a Hamiltonian path or 400-sized maximum coclique was made. The independent-endpoint condition is stronger than the earlier generic subset estimate and is exactly what gives enough matching slack at nine child shores. The underlying degree-57 graph is still hypothetical; 1739 is an upper bound, not a proof of optimality or existence.
