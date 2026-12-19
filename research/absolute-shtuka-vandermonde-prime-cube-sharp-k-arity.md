# Sharp prime-layer cube for any missing-layer arity k

[Hadamard’s Boolean obstruction](./absolute-shtuka-proper-prime-subsets-cube-minimal-marked-layer.md) is the k=2 case of a sharp higher-arity construction. With k distinct missing axes per layer and m designated prime registers, the minimal fully separated board on which **every proper subfamily attains all its separate maxima** has k^m columns. At equality its addresses form a Cartesian k-ary cube. On that cube the whole common-law valuation body is the cube with one corner cut off, scaled by binom(k,2).

## One CRT packet and all its common-law reports

Take the N=k^m addresses x∈(ℤ/k)^m, with code names c(x)=0,…,N−1. Choose distinct primes p_i>N, and let the integer mark t_x satisfy
```
t_x ≡ x_i + p_i c(x) (mod p_i²).
```
Then for distinct x,z the valuation at p_i of t_x−t_z is exactly 1 when x_i=z_i and 0 otherwise. Append the k ordered original columns 1,t,…,t^(k−1) to the identity block as in the [Vandermonde layer program](./absolute-shtuka-vandermonde-multiple-missing-layer-tree-program.md). Every layer omits k distinct axes, and the p_i-price is the number of its unordered address pairs agreeing in coordinate i. Write D=binom(k,2)>0. All coordinates of the price vector are in [0,D], and their sum is at most (m−1)D because each pair differs somewhere. This remains true after averaging.

For any nonempty set J of coordinates, take the k addresses obtained by varying a single parameter through all k values *diagonally* in J and fixing the other coordinates. On this subset a register in J reads 0 and a register outside J reads D. Translate the whole subset uniformly in (ℤ/k)^m. Every named axis then has missing probability k/N, and the valuation report is unchanged, since translation preserves agreement. Thus the common-mass law realizes every corner of [0,D]^m except the all-D corner. Their convex hull is exactly
```
{ z : 0≤z_i≤D,   Σ z_i≤(m−1)D }.
```
It follows that every proper subset of primes achieves its separate maxima by choosing J inside the omitted coordinates; all m cannot do so. The best equal-weight sum of designated valuations is exactly (m−1)D, and the best simultaneous uniform coordinate floor is (1−1/m)D. No claim is made about non-designated primes of the CRT lifts.

## Sharp size and rigidity of the abstract address bank

Now allow arbitrary coordinate alphabets, with injective full addresses and uniform positive missing marginals. If the report saturates the maximum D in all but coordinate i, every selected k-subset lies in a fiber fixing those other coordinates. Since each vertex has positive missing marginal, every such fiber must have size at least k. Conversely, for one omitted coordinate, uniform sampling of k distinct members within each fiber, with fiber probability proportional to its size, gives exactly uniform missing marginals and saturation. So the hypothesis is equivalent to every coordinate-line fiber through every vertex containing at least k names.

Project away the last coordinate. Every projected address has at least k lifts, and the projected bank inherits the same fiber condition for the other coordinates: fix an actual lift's last value and vary in one of those coordinates. Induction gives at least k^(m−1) projected addresses and hence at least k^m total. If equality holds, the projected bank is the full product of m−1 k-element alphabets, and each projected address has exactly k last-coordinate values. For any two projected addresses on the same coordinate line, their lift sets must coincide: a fixed lift value must occur at all k projected positions on that line, to supply the required k-point fiber. Connectivity of the projected cube makes the lift set constant throughout. This proves the equality case up to relabeling of alphabets.

The minimality concerns the fully separated address model with fixed k and positive equal marginals. The [separate-prime simplex](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md) instead forces pairwise incompatibility and does not have this proper-subfamily property. The [ordered arithmetic gap](./absolute-shtuka-primewise-layer-entropy-gap-arbitrary-factor.md) separates optimizers on one board but uses another objective. The [branched compatible-moment law](./absolute-shtuka-affine-branching-quotient-joint-image-moments.md) illustrates the same need to constrain shared marks jointly, in a different linear model. None implies the source arithmetic height axiom.
