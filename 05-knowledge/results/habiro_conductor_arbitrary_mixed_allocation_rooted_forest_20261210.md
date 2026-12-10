# Every fixed mixed-sign conductor allocation has an exact rooted-forest test

This extends the [positive rainbow-forest optimization](https://github.com/eliottcassidy2000/math/commit/70df25a2620399c37bd6bc4b053f38e8488b2214) and the [two-negative-site case](https://app.slack.com/archives/C0CR5PHT4LR/p1796931825274079). For each inertia axis i fix its positive bundle size m_i≥1 and the signs of all its conductor sites (positive primes 1 mod 8, negative signed discriminants −q with q≡7 mod 8). Let O be the axes with an odd count of negative sites. Among arithmetic realizations with those prescribed signs, the smallest possible binary coefficient kernel dimension is
\[
 \Delta=\max\left(0,\ \max_{\substack{S\subseteq [r]\\ |S|\ge2}}
       \left\{\binom{|S|}{2}-\sum_{i\in S}m_i+
                       \mathbf1_{\{|S\cap O|\le1\}}\right\}\right).
\]
The allocation question depends only on the bundle parities, not the individual signs. This counts detection in the finite coefficient model, not the actual Habiro square.

## The exact available columns and a sparse representative family

There is one column per unordered axis pair ij. A Legendre bit on one pair of sites in distinct bundles toggles exactly the two corresponding rows of its column. The two entries for that site pair have opposite parity exactly when both site discriminants are negative, by quadratic reciprocity. Hence the possible column vectors are a translate of the even-sum space on the union of the two bundles. They are **all** even vectors there unless both axes are in O, and **all** odd vectors there if both are. The adjective “all” follows because the incidence vectors of the complete bipartite site graph span its whole even-sum space. The bits for distinct column colors are disjoint sets of site-pair variables, and CRT plus Dirichlet realizes arbitrary such bit assignments by choosing the conductor primes successively with their prescribed residue modulo 8.

Add one common auxiliary root, not a conductor site. For an even color ij, keep only the available incidence columns of site edges between its two bundles. For an odd color ij, keep only the available singleton columns at sites in either bundle, represented as edges from the root. These sparse options span the full available column space for each color: interpret the root coordinate as deleted from the incidence vector. Thus an optimal selection can be certified by a forest with at most one edge of each color, where root edges encode odd columns rather than additional primes. To realize the selected vector arithmetically, subtract its fixed reciprocity offset and route the even difference on a spanning tree of the complete bipartite graph for that color.

For a set F of colors, draw its graph on the inertia axes. On each nontrivial component S of this graph all incidence options in union span at most the even space on its sites if there is no odd color. In that case every edge of the axis graph supplies the full even space of its incident two bundles, so connectedness gives exactly rank Σm_i−1. If there is an odd color, its singleton options span the whole coordinate space on the two incident bundles. Along any adjacent color the span then extends to the entire next bundle, using even differences or further singletons. Thus the rank is Σm_i. Separate components have disjoint physical site supports, even if the auxiliary root is shared.

The partial transversal form of [Rado's criterion](https://doi.org/10.1093/qmath/os-13.1.83) now gives deficiency max_F(|F|−rank(F)). For clarity one can add that many independent new dummy vectors, available to every color, use the full transversal theorem, then discard its dummy choices. Unchosen colors can receive arbitrary available columns: they cannot reduce the attained rank.

## Why just one clique suffices

Complete a nontrivial component to the clique on S. If this adds no odd color to an even component, the rank is unchanged. If it adds an odd color, the rank increases by just one and at least one color was added. Thus completion never worsens the deficiency. Joining two nontrivial cliques on S,T adds |S||T|≥4 colors and adds at most two to the rank, so a maximum is achieved by a single clique (or the empty color set). Its rank is exactly the one used in the displayed formula.

For computation, sort the bundle sizes separately in O and its complement, then test pairs of prefixes. For example, on four axes with sizes (1,1,1,3) and total six sites, full detection holds if and only if at least two of the first three axes have odd negative count. Two odd axes elsewhere do not automatically pay the proper-clique deficit.

Here is a six-prime arithmetic witness with three odd singleton axes:
\[
 (-7),\quad(-23),\quad(-31),\quad(41,113,449).
\]
Writing the Legendre bit as 1 for nonsquare, the ordered matrix (p_i/p_j) among 7,23,31 has 1 precisely at (7,23),(23,31),(31,7). The three-by-three cross matrix from those primes to 41,113,449 is the identity, by modular exponentiation. Thus the odd colors are singleton pins at three different rows and the remaining three colors are distinct site edges to the fourth bundle. The six selected columns are independent, and no auxiliary root prime is used.

## Only the smallest tight prefix needs sign repair

The formula above can be evaluated even more simply when the bundle sizes are fixed and signs may be changed. Write
\[
 f(S)=\sum_{i\in S}m_i-\binom{|S|}{2},\qquad h=-\min_{S\subseteq[r]} f(S)\ge0.
\]
Any two minimizers S,T are comparable by inclusion. Indeed
\[
 f(S)+f(T)-f(S\cap T)-f(S\cup T)=|S\setminus T|\,|T\setminus S|.
\]
For two minimizers the left side is nonpositive, so the product is zero. In particular all nonempty worst cliques form a chain, with a unique smallest one S_* if any exists. It is found by sorting the bundle sizes and taking the smallest nonempty minimizing prefix. A proper minimizing prefix has no tie across its boundary, since a tied exchange would yield two incomparable minimizers.

If there is no nonempty minimizing set, the attainable coefficient kernel is zero for every sign allocation. Otherwise it is **h** if S_* contains two odd-parity bundles and **h+1** if it does not. To see this, only maximizing cliques of the unmarked deficiency −f(S) can add one to h: any nonmaximizing integer deficit is at most h−1. Because the maximizers are a chain, marking S_* with two odd bundles marks every larger maximizer. Thus allowing signs improves the unsigned optimum by at most one, and the minimum number of individual site flips to obtain that improvement is max(0,2−|O∩S_*|). The same criterion characterizes all sign allocations achieving full detection when h=0.

For the sizes (1,1,1,3), the three small bundles are S_*. This is why the example above uses odd singleton axes, and why putting odd mass only on a larger bundle together with a single small one leaves an invisible direction despite having the correct total prime count.
