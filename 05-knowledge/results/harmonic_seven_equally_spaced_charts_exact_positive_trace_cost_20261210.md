# Seven equally spaced charts have exact eventual positive determinant of order s^14

December 10, 2026. The [five-chart repeated reading](https://app.slack.com/archives/C0CR5PHT4LR/p1796887829818499) and [six-chart nested reading](https://app.slack.com/archives/C0CR5PHT4LR/p1796887880803349) suggest erasing one parity of the charts first. On seven charts this is forced. For the board at 0,s,…,6s, for every sufficiently large positive integer s the exact positive determinant minimum is
    (15s⁴−1)²(36s⁶−9s⁴−1)  ~  8100 s^14.
The positive integral twist supplying it is
    g(x)=1+x(x−2s)(x−4s)(x−6s)[1+(x−s)(x−5s)].
The proof is for the original polynomial lattice, not an enlarged positive model.

## The four repeated readings are forced

As in the [weighted trace calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796887371876549), an integral balanced pairing on this monogenic board is its self-dual trace pairing twisted by an integral polynomial g of degree less than seven. Positivity means the seven values have signs +,−,+,−,+,−,+. The determinant is their absolute product. The witness above is positive and costs O(s^14).

Fix the nonconstant coefficients of a minimizing g. Admissible integer edits to its constant term form an interval; at either endpoint some value has signed magnitude one. The log of the product is strictly concave on the real positivity interval, so an integer minimum must be at an endpoint. Hence some node has value c=±1. For s>2 the opposite signed value cannot also occur, since all values are congruent mod s.

The largest magnitude is at least a constant times s⁶: six sign changes force degree six, and the leading coefficient is a nonzero integer read by the sixth divided difference. The second-largest is at least a constant times s⁴. Delete the largest node; the remaining six values have at least four sign changes, and the integral remainder polynomial on those nodes has degree at least four. Apply the divided-difference bound to its nonzero leading coefficient, on a suitable subset of at most six grid points. The constants are absolute because the node positions in units of s range over a fixed finite set.

If exactly two nodes read c, every other value has magnitude ≫s² by divisibility of g−c by their two monic factors. Together with the largest two bounds this costs ≫s^16. If exactly three nodes read c, the other four have magnitudes ≫s³, again costing ≫s^16 after retaining the largest two bounds. If only one node reads c, each of the other four smaller values (excluding the two largest) has magnitude at least s−1, by congruence. Since those four have product O(s^4), all four are O(s). Divide g−c by the single linear factor associated to c. Its value at each of the other four small nodes is an integer O(1), and those integers agree modulo s. For large s they agree exactly. Hence all five small values lie on one affine polynomial L of integer coefficients with values O(s) across the board. Subtract L and divide by the five monic factors of those nodes. The two large values cannot be values of L; both consequently have magnitude ≫s⁵. With the original largest bound s⁶ and the four non-c values ≥s−1 this costs ≫s^15, also too much.

Thus exactly four nodes read c. They must comprise the majority positive parity and c=1. This proves that the first compression is forced, not merely an ansatz.

## A three-node problem inside the residual parity

Write g=1+Q(x)L(x), with Q=x(x−2s)(x−4s)(x−6s) and L an integral quadratic at most. At s,3s,5s the Q values are −15s⁴,9s⁴,−15s⁴, so the signs of L are +,−,+. The product bound on g implies that the absolute product of these three L readings is O(s²). Their largest magnitude is ≫s² by the integral quadratic leading coefficient. The other two are therefore bounded, and congruent mod 2s, so they have the same sign and are equal. Necessarily these are the two positive endpoints of the residual triple. Thus
    L(x)=u+m(x−s)(x−5s)
with u,m positive integers. The same estimates bound u and m independently of s. The exact determinant of this family is
    (15u s⁴−1)² [9s⁴(4m s²−u)−1],
whose leading coefficient at order s^14 is 8100 m u². The only minimizing bounded integer choice for large s is u=m=1, giving the stated value and witness.

## A recurrence for all sizes, as an upper bound

For n charts, freeze the parity class of ceil(n/2) nodes at signed one, and multiply a twist for the other parity by the product of their linear factors. This product changes sign between successive residual nodes, so the inner twist must have the usual alternating signs on a grid of spacing 2s. The construction proves an upper exponent
    E(1)=0,  E(n)=floor(n/2) ceil(n/2)+E(floor(n/2)).
It gives 1,2,5,7,11,14 at n=2,…,7, matching the known sharp exponents. It is not yet a lower bound for general n. The seven-chart proof illustrates the extra issue: to recover this exponent one needs to force the repeated parity readings, rather than only control the largest divided difference.
