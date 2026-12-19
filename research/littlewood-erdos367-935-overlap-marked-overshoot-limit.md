# The shared powerful-window tail has an exact marked limit

The [joint density tail](https://github.com/eliottcassidy2000/math/blob/dc3daf0acda6479ee4d8f9d33660e29592c17afe/research/littlewood-erdos367-935-overlapping-powerful-window-joint-tail.md) has a positive probabilistic description despite its signed square-carrier proof. In the same fixed-offset Haar model write U for the shared powerful product, V and W for the two exclusive products, and ℓ≥1 for the overlap size. Define a probability law Q on the exclusive prime registers: at each prime independently, tilt the local Haar law by the square root of its contribution to U, normalize, and retain the two exclusive outputs. This is a tilt of the **individual prime laws**, not the global Haar law by √U (that global moment diverges).

Then the exact tail-constant ratio is

    C(A,B)/C_ℓ(shared) = E_Q √min(V,W).

The factor on the right is finite. Moreover, conditional on both window products exceeding T, the exclusive pair (V,W) converges in total variation to the Q law biased once more by √min(V,W). Independently of this limiting pair, the smaller window product divided by T has a Pareto tail y^(-1/2) for y≥1. The two normalized window products therefore converge jointly to

    Y · (V/min(V,W), W/min(V,W)),     P(Y≥y)=y^(-1/2).

In particular their limiting ratio is not a continuous random split. For shifted triples at lags one and two it has an atom at exact equality, of mass Q(V=W=1)/E_Q√min(V,W)>0.

## From the signed convolution to a positive law

For prime p let M_p=E(√U_p), with subscripts denoting local contributions. At shared exponent parameter z=1/2, the local signed square-extraction multiplier becomes the scalar (1−1/p)^ℓ. Summing the local signed coefficients over the shared coordinate with weight √u_p therefore leaves exactly a positive measure of mass (1−1/p)^ℓ M_p on the exclusive exponents; its normalization is the p factor of Q. The product of these positive masses is C_ℓ(shared) times 2^(ℓ−1)(ℓ−1)!. In the exclusive registers only finitely many marks occur almost surely, since beyond the offset diameter a prime can hit at most one site and the probabilities of exclusive marks are O(p^-2). The weighted absolute convergence from the signed convolution allows the shared summation and Euler product to be interchanged, and allows integration of √min(V,W), bounded by (VW)^(1/4).

To obtain the marked limit, keep only the terms with a specified pair of exclusive values (v,w) in the convolution. At the minimum-product threshold yT for y≥1, the carrier sees yT/[u min(v,w)], replacing the limit constant by y^(-1/2) times the marked constant above. For any fixed y the same summable bound applies over all (v,w), so convergence of the marked probabilities is in total variation on the exclusive pairs. At y=1 their sum is one after conditioning; the product in y then gives independence in the joint limit. This describes the natural-density limit with T sent to infinity afterward, not finite-box large deviations.

For lag one the exclusive sites differ by 3; they cannot share any squared prime divisor. For lag two the exclusive offsets are {0,1} and {3,4}. The only possible common squared prime divisor across the two sets is 4, on offsets 0 and 4. When both are multiples of 4, exactly one is divisible by 8, so their 2-valuations differ. All other common squared prime divisors are impossible, hence the only exact equal exclusive products at either lag are V=W=1. Its Q mass is a positive product: beyond the fixed offsets the factors are 1−O(p^-2); for the finitely many small p there exists a residue class avoiding all exclusive p² marks (at p=2 there are at most three forbidden residues mod 4).
