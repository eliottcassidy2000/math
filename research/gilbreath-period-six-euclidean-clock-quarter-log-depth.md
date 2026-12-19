# A period-six Euclidean phase doubles logarithmic Gilbreath sign depth

The [rounded-envelope collar](https://github.com/eliottcassidy2000/math/blob/daf5085e102f7cfa944cd248e67bc77bd0ac3187/research/gilbreath-log-depth-collars-round-after-multiplication.md) preserves logarithmically many strict signed comparison layers at the same leading integer height. Its generic phase word has amplitude O(poly(r)2^r) for r layers. An explicit six-site phase needs amplitude only O(r). This improves the depth to **any r=floor(c log₂ m) with c<1/4**, at common endpoint (1+o(1))2^(m+2) for the rank-one order-m Pascal packet. As before, neither apex nor primality is prescribed.

## A bounded phase from an exact Euclidean clock

Take K=r+2 and repeat the triple y=(1,K,K+1). Its cyclic absolute-difference iterates, as unordered triples, are
    {1,K−j,K−j+1}
for j from zero until the second entry reaches one. Indeed the three differences of a three-site cyclic word are the three unordered pairwise distances. Thus every needed entry through depth r−1 is a positive integer. Integrate it with alternating signs:
    v_(i+1)−v_i = (−1)^(i+1) y_i.
The signed sum over six sites is zero (the second triple cancels the first), so v is six-periodic. Each even v_i is higher than its odd neighbors. Rotate it by an even shift and translate vertically so a global minimum sits at i=−1 and equals zero. Such a minimum is necessarily at an odd index because each even index has smaller neighbors. All remaining v_i are nonnegative and V=max v_i≤4(K+1). The marked gap-1 boundary is modeled by this same v_(−1)=0; it needs no exceptional tie test. The first absolute difference row of v is y, so every needed comparison is strict with unit margin. This replaces a large generic finite read by a literal period-three difference orbit and its period-six primitive.

## Price the envelope at this smaller amplitude

Use a_i=binom(m+1,i) and the geometric envelope D_i from the rounded-envelope proof, with a cushion Σ_{j≤r+2} exp(−|i−j|/H)a_j for the initial gap 1. Put
    H=2^(r+12) V(r+2),      λ=2^(r+12)(r+2),
    P_i=2+2 ceil(λ D_i v_i/2).
The added 2 ensures positive even gaps even at other minima of the phase word. The common pinned gap is 1; the two sets of other gaps are 2a_i+P_i and 2a_i+2(−1)^i a_i+P_i, with equal total. On each window freeze a,D at the named site. With frozen a, their first difference rows differ by the constant 4a, because even sites are higher in the phase word. Higher frozen comparisons therefore have identical signs and magnitude at least λD. Near the pinned gap compare both to λD v with the original v_(−1)=0, absorbing the gap 1 and boundary Pascal heights in the cushion.

The sup-norm errors before differencing are less than 4 from rounding plus positivity, O(λD·V(r+2)/H) from freezing the envelope, and O((r+2)D) from freezing or removing the Pascal part. Multiplication by at most 2^r for the comparison still leaves each error below the frozen margin in aggregate, using the displayed constants. Thus exact signs persist, not merely parity or weak inequalities.

Now λ V H = poly(r)·4^r. Geometric summation gives total overhead O(poly(r)·4^r [M+(m+2)^(r+3)] + poly(r)·2^r m), where M=max a_i=Θ(2^m/sqrt m). At r=floor(c log₂ m), the first term with M is o(2^m) if 2c<1/2, and the boundary and linear terms are subexponential. The first-layer lower bound gives the matching leading cost.

Archive connection: the [periodic clock and named comparison seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) now has an explicit Euclidean state, and the [guarded low-bit pairing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) is the alternating integration over an odd-length period. The tight leading height still says nothing about the full consecutive-prime wall.

## Three-phase linearization improves the constant to 1/(2 log₂ 3)

The period-three Euclidean comparison signs make the actual signed transfer smaller than the worst-case 2^r Lipschitz bound. Under a fixed sign sheet, one absolute-difference step is linear, L_s=D_s(S−I), where S shifts one site and D_s multiplies by the fixed comparison signs. After the first layer of the period-six primitive, each subsequent sign row is period three and contains both signs: it compares an unequal cyclic triple of positive values.

Group sites in blocks of three and let z be the unit-circle shift parameter. For any mixed period-three sign vector s, the absolute entries of (S(z)−I)D_s(S(z)−I), after a cyclic reindexing, are bounded by
    K = [[1,2,1],[1,1,0],[0,1,1]].
Indeed at site i its three coefficients are s_i, −(s_i+s_(i+1)), s_(i+1), with only unit phase factors at wraps. Exactly one adjacent sign pair agrees. The matrix K has squared singular values 9,1,0, so every such pair of signed difference steps has ℓ² symbol norm at most 3, regardless of the second sign row. A remaining single step has norm at most 2. By Parseval the coefficient row of a d-step comparison has ℓ² norm bounded by a constant times 3^(d/2). It has at most d+1 spatial coefficients, giving a signed-sheet sup-norm error factor at most C sqrt(d+1) 3^(d/2). The first period-six step can be paid separately at cost 2; a final un-signed comparison has the same one-step bound. The estimate is uniform in phase and in the position of the observation window.

Use this signed error factor in the frozen-window proof. Formally induct on depth: once earlier signs are certified, the difference from the frozen model on that window follows the same linear transfers, so the bound proves the next signs using their strict margin. The frozen H row's constant offset after its first difference is harmless. A larger constant in H and λ accounts for the first and last single steps. Taking H and λ to be poly(r) times 3^(r/2), with H also paying the amplitude V=O(r), makes the total overhead poly(r)·3^r [M+(m+2)^(r+3)] plus a lower-order linear term. Therefore the same leading height holds for **every c<1/(2 log₂ 3)=0.315464876…**, with r=floor(c log₂ m). This is a signed-sheet estimate, not a uniform claim that arbitrary absolute-difference trajectories have smaller Lipschitz norm.

## Combine the Gaussian envelope with the exact six-step symbol: c<0.825927

[Euler's Gaussian envelope](https://github.com/eliottcassidy2000/math/blob/3d6a500bf28037ccc1b57c40ee6127d2bfbdc25a/research/gilbreath-half-log-depth-gaussian-sign-collars.md) has total mass O(M) and relative drift O(r/sqrt(m)) in each comparison window. It combines with a sharper linearization than the two-step norm estimate. Let R≈12.4001150395 be the largest root of
    R³−14R²+25R−64=0.
At the same leading integer height we can preserve **every r=floor(c log₂ m) with c<3/log₂ R≈0.8259271528**.

The period-three sign vectors during the six Euclidean stages of a depth block are
    (++−), (−+−), (+−+), (+−−), (−++), (−−+).
Compute P(z) as the product, in that order of action, of L_s(z)=D_s(S(z)−I), with S(x₀,x₁,x₂)=(x₁,x₂,z x₀). Its characteristic coefficients are
    trace(P)=−3+8z−3z²,
    sum of principal 2-minors=3−6z+7z²−6z³+3z⁴,
    det(P)=−(z−1)^6.
These also follow immediately by multiplying the six 3×3 matrices. For |z|=1, set x=1−Re(z)∈[0,2] and write a characteristic root as λ=z(2x+v). The reduced equation is
    v³ = 2v²+(20x−1)v+32x²−2x.
For x≥1/16 the coefficients on the right are nonnegative and increasing in x. The companion matrix is nonnegative with spectral radius equal to its positive root, monotone in x. Thus |λ|≤2x+radius≤4+radius at x=2; this upper bound is attained at z=−1. For x≤1/16 the Cauchy bound gives |v|≤3, far below the resulting maximum. At x=2 the equation for u=2x+v is u³−14u²+25u−64=0. Therefore the exact maximum spectral radius of the six-step symbol is R. Cyclic shifts of the six stages have the same characteristic polynomial, and spatial rotations conjugate by a unitary shift for |z|=1.

Uniformly on the circle, Schur triangularization in dimension three bounds the k-th power of the six-step symbol by O((k+1)² R^k): the matrices are bounded and an upper-triangular term has at most two off-diagonal transitions. Use Parseval and the width of each comparison stencil as before. Including incomplete blocks and the first period-six layer, the signed sup-norm error over r levels is at most a polynomial in r times R^(r/6).

Finally take the Gaussian E_i and pinned-boundary exponential envelope from Euler's proof, and replace its parameter λ by a polynomial in r large enough times R^(r/6). Its drift term after signed amplification is poly(r) R^(r/6)/sqrt(m)=o(1) relative to the frozen margin for the claimed c. Its leading-height overhead is at most poly(r) R^(r/6)·M plus the subexponential pinned-boundary cost, and M=Θ(2^m/sqrt m). The same inequality makes that overhead o(2^m). Induct through the signs on each window so the fixed-sheet estimates apply; the desired margin proves the next sign. The bound R refers to this Euclidean phase's symbol, not to an arbitrary difference triangle, and the construction still does not reach the apex.
