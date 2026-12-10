# Negative Pollock punctures can force exact zeros

This sharpens the [signed-graph growing-menu calculation](https://github.com/eliottcassidy2000/math/tree/4ce377ca7b303d2e201314f490234f2e65ef6cfc/05-knowledge/results/pollock_vertical_growing_menu_signed_graph_20261210), not the separate optimum on the number of marked extremes. Here a discarded position is determined, rather than merely untested.

Use the vertical Pollock observable B=2U+sV from that note, at a split-branch prime and ε=χ(−3). For equally spaced shifts index the short edges by (i,i+1) and long edges by (i−1,i+2). An extreme E∈{−3,6} forces both cubic signs positive, hence (s,l)=(+,ε). At negative twist χ(−243)=−1. In short-edge vertex differences x_i∈F₂, the observed signs are

    s_i=−(−1)^x_i,
    l_i=−(−1)^(x_(i−1)+x_i+x_(i+1)).

Thus E forces x_i=1 and x_(i−1)+x_(i+1)=1. In EE_E at the first gap, the second E forces x_gap=0, and the two marked neighbors have x=1. So s=l=−1 there, and the second cubic's sign is εsl=−1 as well. Both cubics are transpositions, giving U=V=0. All branch points of that gap are among previously excluded marked branch points (the short and long endpoints sit in the neighboring branch sets); no new exceptional input appears.

Consequently the nonwrapped menu of m marked pairs with one gap between consecutive pairs gives the entire word EE0EE0…0EE. Every E can independently be assigned −3 or 6. There are k=2m marked sites and r=3m+1 incidence rank in the existing menu law. If b extreme entries are −3, the full word retains the count

    p·2^(−r)·9^(−k)·4^b + O((k+1)(16/9)^b sqrt(p)).

For b=2m one obtains the contiguous length (3/(14 log 2)−δ) log p for any fixed δ>0 and sufficiently large eligible p, with roundoff implicit. This is a finite-field statement, not integer coverage. For h_i=2ai, direct replay at p=10007,a=3761,t=1033 gives (−3,−3,0,−3,−3); at p=65519,a=359,t=10356 it gives (−3,6,0,−3,−3,0,−3,−3).

## Exactly what the marked signs force at any other site

In the incidence graph of marked extremes, use the required edge labels after removing each leading constant's quadratic sign. A test edge has a forced raw label if and only if its endpoints lie in the same connected component; the value is the product along any path connecting them. This follows by independently switching the two vertex signs of whole components (and treating an unseen vertex as isolated). Thus an unmarked position is forced to have both cubic signs negative if and only if both of its edge labels are forced and give s=−1 and l=ε. In that case all its finite branch points were already omitted and B=0 deterministically.

This is also the only way any given reading is constant on the entire compatible unramified Frobenius coset. For a fixed sign pair, the full A₃ product allows every even cubic independently to have trace 2 or −1; hence variation exists as soon as one cubic sign is positive. This uses the distinct branch characters and tame monodromy argument from the menu proof, now including the extra site. On positive twist a marked extreme has both raw labels positive, so a forced short label is positive and no omitted position is forced to zero. Nonconstant on the coset means represented asymptotically for fixed-size eligible menus by the character bound; it does not claim every individual small prime realizes the alternatives.

## Seven-symbol extension with an exact uniform error factor

For a prescribed B word, the possible (U,V) are

    6:(2,2)  4:(2,0)  3:(2,−1)  1:(0,−1)  −3:(−1,−1)
    0:(0,0) or (−1,2)            −2:(0,2) or (−1,0).

For the latter two values, omit the short-edge constraint: the long factor sign is respectively ε and −ε independently of the short sign. Conditional on s=−1,+1, the local cyclic probabilities are (1,2/9) for 0 and (1/3,2/3) for −2. All other symbols pin both signs. On the required partial graph, a negative cycle means no nonsingular word. Otherwise the leading density is 2^(−incidence rank) times the average product of these local probabilities over the full sign extensions, including the fixed local factors (1/9,1/3,2/9,2/3,4/9 respectively for 6,4,3,1,−3). Those conditional weights are independent only **given** the full signs, not unconditionally.

For arbitrary k-site words (including growing k), the absolute error is bounded by

    O((k+1) sqrt(p) ∏_(sites i) c(B_i)),
    c(6)=c(4)=1, c(3)=c(1)=4/3, c(−3)=16/9,
    c(0)=19/9, c(−2)=2.

Indeed expand the S₃ class indicators I,T,C for identity, transposition, and 3-cycle in normalized coefficients against trivial/sign/standard irreducibles: I=(1,1,2)/6, T=(1,−1,0)/2, C=(1,1,−1)/3. First add the two tensor terms for ambiguous symbols, then sum absolute coefficients times representation dimension, giving the stated c. With t varying, the tame trace estimate from the menu proof gives O((k+1)sqrt(p)) times dimension for each tensor term; all split branch points number at most 4k. If the zero is forced by the graph, omitting it before the expansion is what preserves the sharper original error estimate rather than paying 19/9.
