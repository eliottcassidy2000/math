# Each additional forbidden color costs one unit of width

The [mixed-color runner-up](https://github.com/eliottcassidy2000/math/blob/17a5cef69920bd214cf932b7fc2cb94c80a2b2f2/research/gilbreath-crown-global-mixed-color-runner-up-all-width.md) is the two-color case of an exact palette law for connected closed shores.

Fix m≥4 and 2≤q≤min(m,K−1). Among closed forbidden rectangles having a connected shore and using at least q distinct forbidden colors, the largest product of independently readable banks is

    T(floor((K−q)/2)) F(ceil((K−q)/2)),
    T(w)=binomial(w+m−1,m−1), F(w)=T(w)−w−1.

This same value is attained using exactly q colors. If K≤q then there is no positive product in this connected class. No assumption about disconnected pairs is made for q>2.

## The palette is the support of the corner

The connected shore is a simplex α+Comp(w), with |α|=K−w. Its opponent, by closedness, is the union of corners b_i≥K−α_i+1 over i with α_i>0. This follows because the unique violating color is constant across a connected shore for each b, and every coordinate attains α_i individually. Every positive coordinate of α therefore supplies a color (its pure opposite is present), and there are no other colors.

For an actual palette of size p, each of these opposing corners has integral rank F(α_i−1). Their total rank is at most the sum. Strict discrete convexity of F and F(0)=0 concentrate that sum in one component, bounding it by F(K−w−p). A connected shore has rank at most T(w). Thus for at least q colors we get T(w)F(K−w−q), with zero understood if insufficient width remains. The strict interlacing of the T and F successive ratios, proved in the linked two-color note, yields the unique maximizing w=floor((K−q)/2) for positive product. In particular at any positive optimum p=q and, up to choosing the main color, α has q−1 unit entries and exactly one other positive entry: strict convexity rules out two positive residual widths.

## All q−1 guards are invisible to the read map

Take α=(K−w−q+1,1,…,1,0,…), with q−1 ones. The opponent comprises one high-color simplex and q−1 pure-color guards. They use q distinct forbidden colors, but the pure guards have identically zero coefficient on the zero-marginal lattice. So the opponent rank is exactly F(K−w−q), integrally.

Every mark on the connected shore is independently readable over the integers. As in the [two-color construction](https://github.com/eliottcassidy2000/math/blob/0b2efd460fcd2f69688d6e45445457ef01bee678/research/euler-gilbreath-crown-sharp-mixed-connected-runner-up.md), an additive marginal function supported there vanishes on the two full faces for any two positive coordinates of α. Each face forces all slopes of its other colors to be constant and equal. The two faces share colors and together force one common slope across all colors, hence the function vanishes. This works over every field, and the saturated marginal lattice then gives a split integral read map onto the whole connected shore.

For K=8,m=4, the optimal connected capacities with q=2,3,4 are 320,160,70 respectively. For q=3 the factors are T(2)=10 and F(3)=16. In the q=4 optimum the connected translation is (3,1,1,1) at width two, and the 10×7 bank has three guards. Those guards are not removable if one wants to keep the same closed shore or palette, even though they record no hidden coordinate.

This is finite crown geometry, not a statement about consecutive-prime realization.
