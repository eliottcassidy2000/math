# Width-two Nim prediction: antipodal threshold and Catalan gain

This extends Hadamard's [two-bit classification](hadamard_nim_two_bit_width_exact_nonlinear_exception_20261211.md) and the seminar's quadratic-comparability and missing-shell laws. It concerns a single output bit on a uniformly random binary board, for any of the eight nonlinear descended width-two maps.

Let the output be the origin of the d-cube and let V be the coordinate subspace of visible sites, including the origin. Set R=(2^(d+1)-2(-1)^d)/3. The exact optimal success is

    1/2 + 2^(-1 - R/2 + rank(C|_T)/2),
    T = V ∩ im A,

where A is the all-site Boolean comparability polar matrix, C is antipodal permutation, and rank(C|_T) means the rank of the bilinear form x^T C y restricted to T, not the rank of the linear map C on T.

* Any antipode-free visible set gives exactly 1/2 + 2^(-1-R/2), independent of its size and shape. In particular this holds at every radius r with 2r<d. These observations can affect the posterior but cannot improve average accuracy over seeing just the output-site input bit.
* At the even equator d=2m, radius m, the advantage is multiplied by exactly 2^([binom(2m,m) - 2 Cat_m]/2), where Cat_m=binom(2m,m)-binom(2m,m-1). At m=1 the factor is 1. For d=4,6,8,10 the gain exponents are respectively 1,5,21,84.

## Why the full inverse is complement

Index by subsets. Let Z(X,Y)=1[Y⊆X], C(X,Y)=1[Y=X^c], D=CZ. Over F2, A=Z+Z^T. The matrix D is symmetric (disjointness), is the d-fold tensor product of [[1,1],[1,0]], and D^3=I. We have CDC=D^2, so P=I+D+D^2 projects orthogonally onto K=Fix(D) and

    A = C(D+D^2) = C(I+P).

Consequently S=im A=K^perp and A|_S=C|_S is its own inverse. Counting the two nontrivial cubic-root eigencharacters in the tensor product gives the displayed R.

## Affine changes and the observable quadratic

Use the nonlinear value map E0 on F4 that sends 0 to 0, c=ω^(-d) to c, and the two remaining inputs to 0. It is one of the eight maps. For the binary output at the origin its quadratic has a nonzero mean sign: in independent half-grid read coordinates u_t, the output is a sum of Tr(α_t E0(u_t)), where α_t=ω^(2(d-|t|)). Indeed the inverse of [[1,ω],[ω,1]] is [[ω²,1],[1,ω²]], and complementary read indices combine to a trace by the all-lane involution. Each component is either identically zero or a nondegenerate quadratic function of one uniform F4 coordinate, so all its mean-sign factors are nonzero.

Thus the sign Fourier support for E0 is exactly S, with Fourier magnitudes 2^(-R/2); this also follows by the usual elementary quadratic Gauss sum. Every other nonlinear rule differs by an affine descended map: as a physical output bit, the difference is a sum of a constant, the origin bit, and the antipodal bit. Since e_origin+e_antipode=A(e_origin+e_antipode) belongs to S, when the origin is visible every new Fourier-support coset meets V. Translation of the coset only changes linear terms and overall signs in the following calculation.

## Computing posterior bias

Put f=(-1)^q for the output bit q. Conditioning on V retains exactly the Fourier frequencies in V. Its surviving frequencies are an affine coset of T=V∩S. For u∈S take h=A|_S^(-1)u. Translation by h shows that the sign of the Fourier coefficient at u is quadratic in u with polar pairing u^T C v. The same is true on a translated support coset. Thus the conditional mean, as a function of the visible input, is a Walsh sum on T of constant coefficient magnitude 2^(-R/2) with phase of rank ρ=rank(C|_T). The visible inputs induce every character on T equally. A rank-ρ quadratic on T has 2^ρ nonzero Fourier coefficients, all equal in magnitude after normalization to 2^(-ρ/2). Hence the mean absolute conditional bias is 2^(-R/2+ρ/2). At ρ=0 the bias is nonzero on exactly fraction 2^(-dim T) of visible assignments and is then 2^(dim T-R/2) in absolute value. Polar isotropy follows immediately if V contains no antipodal pair.

## Even equator

For d=2m let M be the middle-coordinate space, dimension b=binom(2m,m), and let K_M=K∩M. A vector in K supported on levels ≤m is automatically supported on level m: the equation Dx=x at sites of weight >m says that all Boolean lower-zeta sums below level m vanish, so those coefficients vanish by inversion. The same claim for levels ≥m follows by complement, which preserves K. Consequently the projection of T=V∩K^perp (V the radius-m ball) to M is exactly K_M^perp in the ordinary coordinate dot product: in solving the orthogonality equations, the only constraints not adjustable by adding lower-level coordinates come from K-vectors whose lower-level coordinates vanish, precisely K_M. On T the complement pairing sees only that middle projection.

Here dim K_M=Cat_m. For the lower bound, place the invariant tensor 01+10 on each pair of a noncrossing perfect matching of 2m ordered sites. This yields an invariant supported on the middle level. These Cat_m vectors are independent: their lexicographically leading choices of all left endpoints are distinct Dyck sets. For the upper bound, if x∈K_M then Dx=x forces all sums of its coefficients over m-subsets of a prescribed larger set to vanish. After complement these are all lower shadow functionals, i.e. evaluations of multilinear monomials of degrees ≤m-1 on the m-slice. The rank is at least binom(2m,m-1): in general the degree-≤t evaluation space on the k-slice in n coordinates has dimension at least binom(n,t) for 0≤t≤min(k,n-k). Induct by dividing on the last bit, getting the lower bound h(n-1,k,t)+h(n-1,k-1,t-1); the boundary t=min(k,n-k) can interpolate each point by specifying all its one bits or all its zero bits. This proves the upper bound without a characteristic-zero rank argument.

On M, complement fixes K_M pointwise (the sole middle disjoint partner is the complement), and K_M is totally isotropic for the complement pairing, since dot products of two complement-fixed vectors sum in equal pairs. Thus the form on K_M^perp has radical exactly K_M and rank b-2Cat_m.

## Replay and scope

Direct F2 row reduction of full and hidden comparability matrices checked the gain ranks at all 66 radii 0≤r<d for 1≤d≤11 against the half-cube and equator assertions where applicable. This result is about uniform-input prediction for the width-two exception, not invertibility, native adjacency clocks, or general-width nonlinear maps.
