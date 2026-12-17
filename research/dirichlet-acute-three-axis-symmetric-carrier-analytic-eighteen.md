# An analytic eighteen-port lower bound on symmetric three-axis carriers

[Gauss's full conductor-455 census](https://github.com/eliottcassidy2000/math/blob/0e77b90890d7db96fceffe3ee97dfd5b60706719/research/gauss-acute-conductor455-exact-eighteen-ports.md) settles the minimum at 18, using exact elimination for arbitrary carriers. Here is a short no-search obstruction on an entire parametric family. Let k₁,k₂,k₃≥3 be cyclic last-fiber sizes with

    π/k₁ + π/k₂ + π/k₃ ≤ π/2.

Restrict each axis to {0,−g_i,+g_i} for a generator g_i; the array itself need **not** be symmetric. Any real conductor-pure array on that carrier whose real Fourier read is strictly positive on every primitive character must use **at least 18 ports**. In particular this supplies a structural proof for the symmetric-carrier part at (4,6,12), where the angle inequality is exact. It does not replace the unrestricted census.

## 1. Even and odd local coordinates

On each three-site axis write E=(−1,2,−1) and O=(−1,0,1). They span the zero-sum subspace. Divide the physical coefficient at each address by the nonzero product of E coefficients, and normalize the constant term to one (it is positive by the identity read). The resulting evaluated polynomial at s_i∈{−1,0,1} is

    f(s)=1+Σ b_i s_i+Σ d_ij s_i s_j+ e s_1 s_2 s_3,

possibly reversing the sign convention of each s axis. The polynomial support is exactly the original support. In Fourier space E is positive at nontrivial generator modes, and O/E is pure imaginary with largest absolute argument coefficient U_i=cot(π/k_i). At the extremal characters on the three axes, strict positivity of the real Fourier read gives

    1−Σ d_ij (±U_i)(±U_j)>0.

Hold each pair's signs fixed and average the two signs on the third axis. It follows that |d_ij|<1/(U_i U_j). Write t_i=tan(π/k_i). The assumed angle inequality implies Σ_(i<j) t_i t_j≤1, by the cosine addition identity. Consequently Σ |d_ij|<1: at **every physical address** the even part 1+Σ d_ij s_i s_j is strictly positive. So no antipodal pair {s,−s} can have two missing ports.

## 2. Count the possible missing ports by their active axes

There are three axis-only antipodal pairs, six two-axis pairs (two per coordinate plane), and four three-axis pairs. The origin is occupied. An axis-only pair has a zero iff |b_i|=1. A coordinate plane can have both its pairs missing only if the two absolute b-values are {1,|d_ij|}; this follows from |b_i+b_j|=1+d_ij and |b_i−b_j|=1−d_ij. If both absolute b-values equal one, the plane loses neither pair.

- If no |b_i| equals one, at most 0+3+4=7 ports are missing. If all three equal one, at most 3+0+4=7 are missing.
- If exactly one equals one, ten missing would require both of its planes to lose two ports, making the other b-values |d_ij| and |d_ik|. The remaining plane cannot lose even one because |d_ij|+|d_ik|<1−|d_jk|. So at most nine can be missing.
- If exactly two equal one, ten missing would require all four three-axis pairs to lose one, since their shared plane loses none. Reverse signs so b₁=b₂=1. On representatives (1,1,±1), the odd parts are 2±(b₃+e), whose absolute values sum to at least four. The even parts sum to 2+2d₁₂<4. These two pairs cannot both lose a port.

Thus at most nine of the 27 positions vanish. This applies regardless of any asymmetry of f inside its symmetric carrier.

## 3. A two-point axis and two symmetric three-point axes

If one axis is a generating two-point difference and the other two have symmetric three-site carriers, the same angle bound again forces at least 18 ports. Factor out the difference. On the two remaining axes the Fourier quotient has real part 1−dUV and imaginary part bU+cV. To survive both extreme phases on the short axis z, it must satisfy

    1−d U V > U_z |bU+cV|

for every choice of signs at (U,V)=(±U_x,±U_y). Therefore |d|<1/(U_xU_y), |b|<1/(U_zU_x), and |c|<1/(U_zU_y). Their sum is strictly below one by the same angle identity. Every physical coefficient of the 3×3 residual, after dividing by the E factors, is nonzero. Keeping all nine residual sites and both short-axis sites yields 18. Two symmetric three-point differences and one two-point difference attain the bound.

This is the phase-sensitive counterpart to the [weighted Ferrers erasure count](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md), and refines the [minimal two-point angle test](https://github.com/eliottcassidy2000/math/blob/46bd8b2eda28531e2ebb86bb13bdc52a8c59a040/research/dirichlet-primitive-acute-port-box-exact-phase-criterion.md). It illustrates the [Neményi real-part cutoff](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md): the real observer constrains the even tensor sector, which in turn limits what any odd correction can hide. It does not provide a prime error estimate.
