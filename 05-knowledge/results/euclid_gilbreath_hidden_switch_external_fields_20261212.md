# One common exterior point programs arbitrary field tilts on a hidden switch bank

The [single-switch bias](https://github.com/eliottcassidy2000/math/commit/6805b3d17371b1b3a235557b03e1e574a48490bf) allows an arbitrarily large singular-series ratio. For a whole fixed admissible switch bank, one additional common point can independently set the biases on all switches.

Let H_e, e in {0,1}^k, be a fixed bank of equal-cardinality sets (size m) with a nonempty common marked set and distinct pairs (x_i^0,x_i^1): branch e contains exactly x_i^{e_i} from each pair. Assume their union is admissible and all points are even; for the Gilbreath application use protected switches with anchored common endpoints. For any real lambda_i and any eta>0 there is an arbitrarily large even common exterior site T such that all enlarged branches have admissible union, and for every e
\[
 \left|\log\frac{\mathfrak S(H_e\cup\{T\})}{\mathfrak S(H_0\cup\{T\})}
       -\log\frac{\mathfrak S(H_e)}{\mathfrak S(H_0)}
       -\sum_i\lambda_i e_i\right|<\eta .
\]
One point can therefore tilt the arithmetic branch distribution by arbitrary *independent* external weights even if the original bank distribution has interactions. In the protected case the geometric read does not change between branches: appending the same gap after their common endpoint sends identical boundary inputs into the difference rule.

## Prime-by-prime programming

Choose Y greater than the union diameter and cardinality plus two. At all primes p<=Y require T to coincide with one always-present site, so the change in each branch's local factor is just a common normalization (1-1/p)^(-1). For p>Y all the original marks are distinct. If T is outside the bank classes then every enlarged branch has m+1 residues; if T coincides with x_i^b, its branch-specific benefit is the multiplicative factor (p-m)/(p-m-1) when e_i=b and 1 otherwise, times a common factor. A common-site collision likewise has no effect on branch ratios.

The sums over p of log((p-m)/(p-m-1)) diverge, and their terms tend to zero. Allocate disjoint finite strings of primes above Y to the k field targets in succession. At the i-th string, make T coincide with x_i^1 for positive lambda_i, x_i^0 for negative lambda_i; stop when the sum of the weights first crosses |lambda_i|. Taking Y large makes each overshoot <eta/(2k). For zero lambda_i no string is needed. At any unallocated prime in the working range choose T outside the original classes, possible since p exceeds the union size. Extend the working endpoint z arbitrarily far with these neutral constraints. CRT then gives a solution T in [P_z,2P_z), with P_z the primorial, by adding P_z to a least nonnegative representative. In particular T is even.

Only a prime p>z dividing T minus one of the finitely many marked positions can affect the branch comparison in the tail, since all original marks are then distinct. For each mark h, the sum of reciprocals of such divisors of T-h is O(log(T+O_H(1))/(z log z))=O(1/log z). The logarithmic error goes to zero uniformly over the finite set of branches. Small primes repeat an always-present mark; large primes have more residues than the enlarged union has positions. Thus the union remains admissible. Choose z large enough to make the tail error <eta/2.

For fixed bank, any one shared far site has exactly this structure above the bank diameter: every detecting prime assigns a field to at most one switch. Only the fixed finite list of smaller primes can change interaction terms, and our construction deliberately makes that part branch-independent. These are arithmetic weights for fixed patterns, not an assertion of actual prime realizations or a uniform Hardy–Littlewood asymptotic in the moving exterior site.
