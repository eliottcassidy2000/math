# Saturated sieve interactions give parity cuts and a sharp quartic stability law

[Hadamard's interior theorem](https://github.com/eliottcassidy2000/math/commit/31822b56516424ad59181e3de6fe906c1f894c9d) tunes the lower interactions jointly near zero, and [Euler's cubic boundary theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797062955322549) gives a tetrahedron. At general arity the saturated pair face is a cut polytope with a parity restriction for even arities. A small deficit from maximal top interaction forces every pair close to this face, at a rate sharp for the quartic.

Take a finite admissible union of k binary switches, with one optional site per bit in each branch, m sites per branch and a common site. Append r common far sites, 3<=r<=k, neutralizing each prime p<=P by using the common site's residue. Choose P above the bank diameter, the total number of sites, and sufficiently large depending on the finite parameters. Use spins sigma_i in {-1,+1} and write c_J for the Walsh coefficients of the change of log singular series. This is a statement about arithmetic weights, not actual primes.

## The exact face

Fix a set R of r bits. At p>P, the largest absolute contribution a_p to c_R requires r distinct hits, one on a chosen alternative at each bit in R. Orient those hits by eta_i in {-1,+1}. Then a_p is 2^(-r) times the absolute r-th forward difference of log at p-m-r. The sign is (-1)^(r-1) times product eta_i. Let A be the sum of a_p over p>P, and rho be the desired saturation sign times (-1)^(r-1).

At c_R equal to +A or -A, in the closure, the exact possible negative pair vectors (-c_ij) vanish off R and on R are B times the convex hull of (eta_i eta_j) over all orientations of product rho. The pair scale B is the sum of b_p, where b_p is -1/4 times the expectation of the second forward difference of log at p-m-r+U and U has binomial law (r-2,1/2). Thus b_p is positive and comparable to p^-2, whereas a_p is comparable to p^-r. For odd r, simultaneously reversing all orientations changes the product without changing their pair coordinates. For even r, the cut parity is a genuine restriction.

For the local calculation, a full hit gives log(p-m-r+h) up to a constant, where h counts the matched alternatives selected. Extracting a pair coefficient averages the second difference over the other r-2 spins and contributes -b_p eta_i eta_j. At saturation every prime must have its prescribed full hit and sign: all deficits from a_p are nonnegative. The same holds in closure by passing to a diagonal subsequence of local residue patterns; the degree-at-least-two tails are uniformly absolutely summable.

For attainability, assign the weights b_p to the allowed pair vertices according to prescribed barycentric budgets. For P sufficiently large the inclusive prime tail is at least the number of vertices times the next b_p, by the prime number theorem; hence a largest remaining budget can always pay for that atom. Realize arbitrary finite prefixes by CRT. The uncontrolled higher-degree tails vanish uniformly. To obtain convergence with specified linear fields, correct them beyond growing cutoffs by one-hit choices; that supply diverges like sum 1/p, and introduces no higher coefficients at those primes. The remaining uncontrolled linear tail is o(1) for CRT lifts of size exp(O(X)) at cutoff X, as in Hadamard's construction.

## Quantitative stability

Fix one signed saturation face and write delta for A minus the signed observed c_R. A prime that does not make the prescribed full hit and sign costs at least a_p of this deficit. Replace those prime choices conceptually by arbitrary winning orientations. The repaired pair vector is on the face. At each altered prime the pair change is O(p^-2): the number of occupied residues is a constant minus the count of hit alternatives selected, so a pair coefficient is a second difference of its logarithmic factor. The distance to the pair face in infinity norm is consequently at most

    O(sum of p^-2 at bad primes p<=T + sum of p^-2 at p>T)
      = O(T^(r-2) delta + 1/(T log T)).

Taking T of order (1/(delta log(1/delta)))^(1/(r-1)) gives a distance bound of order delta^(1/(r-1)) divided by (log(1/delta))^((r-2)/(r-1)). The repair works on arbitrary legal residue arrangements, not just on configurations made from disjoint degree-specific prime streams.

## Quartic case: opposite edges and sharpness

At positive quartic saturation rho=-1. On R={1,2,3,4} this gives the exact constraints c_12+c_34=c_13+c_24=c_14+c_23=0. The four pair vertices are the star cuts of the four-vertex complete graph. Negative quartic saturation instead makes the opposite edges equal. The same complementary identity holds at the middle degree r/2 for every even r: the two complementary subsets have the same local magnitude, and their orientation products differ by rho.

For sharpness use winning choices at all P<p<=T. Above T choose only two distinct hits on bits 1 and 2, both with plus orientation, and send the remaining new sites to the common site. This is attainable in closure by finite CRT prescriptions with the same tail argument. Those primes contribute no quartic but a negative c_12 of order p^-2 and no c_34. Thus delta is comparable to T^-3/log T, while the violation of c_12+c_34=0 is comparable to T^-1/log T. The distance exponent delta^(1/3)/(log(1/delta))^(2/3) is sharp in order.

Exact sign enumeration for r=3 through 12 checks the vertex counts: 2^(r-1) for odd r and 2^(r-2) for even r at either fixed parity. Pair products determine the spin vector up to simultaneous negation, which preserves orientation parity only at even r.
