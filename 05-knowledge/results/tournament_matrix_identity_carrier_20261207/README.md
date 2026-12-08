# What tournament geometry really preserves about matrix identities

This extends the [two tilings and marked matrix square](../square_clock_two_tiling_fibers_20261207/README.md). A weighted tournament here has diagonal zero and Tᵢⱼ+Tⱼᵢ=1; weights over C or R need not be probabilities. The results distinguish unweighted tests, marked port arithmetic, and an invariant algebra representation.

## 1. Ordinary, unweighted tournaments test every universal word identity

Let P be a nonzero polynomial in noncommuting variables over a commutative unital ring, with scalar coefficients. Pick a word w=w₁…w_d of maximal degree with nonzero coefficient. On the vertices 0,…,d, for each step j=1,…,d use a fresh bit tⱼ to orient the pair {j−1,j} in the tournament matrix assigned to variable wⱼ: the forward entry is tⱼ and the backward entry 1−tⱼ. Fix all other comparisons arbitrarily. A variable repeated in w uses multiple distinct edge bits.

Take the full mixed difference in these d bits of the (0,d) entry of P. Any surviving term must use all d toggled unordered comparisons. It has at most d steps, so it uses each exactly once. The unique such walk from 0 to d is the forward spine, reading w. Thus the mixed difference is exactly the coefficient of w. If that coefficient is nonzero, one board tuple has nonzero evaluation. Constants are immediate at order one. No division by powers of two is involved, so the switch proof also works in characteristic two.

**Consequently ordinary tournament adjacency matrices, allowing the size and the tuple to vary, satisfy no extra universal noncommutative polynomial identities.** Degree d can be certified at order d+1 by at most 2^d settings of one marked family. This does not say a fixed-size algebra has no identities (compare [Amitsur–Levitzki](https://irma.math.unistra.fr/~kassel/PI-USC300909.pdf)), or that a trace-only test is faithful. Raw tournament matrices always have trace zero. For the open word certificate, trace can be made faithful by adding a marked return E_(d,0), since tr(P E_(d,0))=P_(0,d).

## 2. Actual multiplication, closure, determinant, and resolvent

Use disjoint stages V₀,…,V_d and put the binary rectangle A_i on the forward comparisons from V_(i−1) to V_i. Reverse the other comparisons across those adjacent stages, and direct all nonconsecutive comparisons backward. Arbitrary internal directions are allowed. The V₀→V_d corner of the single tournament's d-th power is exactly A₁…A_d: a d-step walk to stage d must gain one stage every time. Thus marks are the ports, not an assumption that all unwanted arcs were removed. Parallel interior lanes add words, identity stages pad lengths, and two output ports compare differences. The weighted version implements real or complex entries directly. Ordinary binary tracks do not implement general signed scalars without an extra weighting or subtraction instruction.

Closing the relay with active arcs around k stages, k≥3, gives the cyclic block matrix L, each block A_i on its indicated forward hop (use identity stages when necessary). For equal square stage size and formal z,

    (I−zL)^(-1)_(0,0) = (I−z^k A₁…A_k)^(-1),
    det(I−zL) = det(I−z^k A₁…A_k).

The first is the walk series for whole laps, the second follows by eliminating the k−1 intermediate stages, whose diagonal blocks are identity. Over a commutative ring, trace of (L^(kr)) is k times trace of ((A₁…A_k)^r) by cyclically rotating the blocks; the marked corner works even if k is zero in the scalar ring. Coefficients of the determinant read disjoint cycle covers with signs. L is an active-edge submatrix of a carrier tournament, not the whole unmarked adjacency: the distinction matters because a closed walk otherwise sees unwanted reverse arcs.

The previous tripartite triangle count is the length-three instance of the matrix multiplication tensor: tr(XYZ)=Σ_(i,j,k)X_ij Y_jk Z_ki for independently marked directed blocks. If the two cyclic orientations are lumped together the cubic term cancels against the product of complementary bits. Thus an *oriented triangle*, not only the cyclic triangle count, transports the full tensor. This re-encodes the tensor, not a better matrix-multiplication exponent.

## 3. The optimal invariant complex carrier

There is a stronger representation with **no port projection between factors**. For N=2n+1, split the centered complex space for the bilinear transpose form as 1^⊥=U⊕V with U,V isotropic dual n-planes. For example, pair a real orthonormal basis of the centered space and use (a+ib)/√2 and (a−ib)/√2 as dual bases. Fix these spaces for all matrices.

For each A let the skew-transpose operator K be zero on 1, act by A+I/2 on U, and by −Aᵀ−I/2 on V. Then T_A=(J−I)/2+K is a regular weighted tournament (row sum n), and

    T_A on 〈1〉,U,V = n ⊕ A ⊕ (−Aᵀ−I).

Now P(T_(A₁),…,T_(A_s)) restricted to the same U is literally P(A₁,…,A_s): addition, multiplication, commutators and any composed polynomial survive untouched. Also det(zI−T_A)=(z−n)det(zI−A)det((z+1)I+A). The **whole** carrier is not a multiplicative copy of A; the invariant marked restriction is.

Optimality holds even without regularity. On a common invariant U representing 0 and I, their weighted tournament difference is skew and acts as I on U. Hence U must be totally isotropic. The zero representative also gives uᵀ(J−I)v=0 on U, forcing U⊂1^⊥. Nondegeneracy of the centered form implies N−1≥2n. Over R the ordinary transpose form is positive definite, so there is no such nonzero real invariant channel at any order.

For real weights there is an optimal **oblique port** alternative on 2n vertices. Require fixed real π,ι with πι=I and πTι=A for every A. The row space X of π and image Y of ι must be disjoint, or pairing a common nonzero vector with itself would give a constraint on A from the skew part. Thus N≥2n. Equality: π=[I 0], ι=[I;I], fix the first principal tournament block B, and put A−B on its forward rectangle to the second block. The opposite rectangle is then forced. Composition is exact with the idempotent ιπ between factors, unlike the complex invariant version.

## 4. How many vertex marks make the full algebra visible?

For an ordinary tournament adjacency T and individual coordinate projectors E_i, the generated algebra has all matrix units reachable by directed paths, and no others. Indeed E_i T E_j produces a permitted unit, and multiplication follows a path. This is full exactly when the tournament is strong; in general it is block upper triangular on the ordered strong components.

For a nonnegative **normal** adjacency T with connected directed reachability (or a connected undirected graph), fewer marks can suffice. Let W=span{T^j e_i: i marked}. Since T* is polynomial in T for a finite normal spectrum, this is a reducing space. Paths between marked vertices produce every marked dyad E_ij, and the powers on the two sides generate End(W). On W^⊥ the marks vanish and the only action is the scalar polynomial in T on each surviving eigenspace. Thus the exact algebra dimension is

    (Σ_λ r_λ)^2 + #{λ:r_λ<m_λ},

where m_λ is eigenvalue multiplicity and r_λ the rank of the selected coordinate projections onto that eigenspace. Full generation means every one of these projections spans.

For prime Paley tournaments of order p≡3 mod4 the two nonconstant Fourier spaces each have dimension (p−1)/2. [Chebotarev's Fourier-minor theorem](https://arxiv.org/abs/math/0308286) makes every set of (p−1)/2 marks sufficient, and fewer cannot suffice. Therefore **three marks at 7, eleven at 23**. Before saturation, s>0 markers give exact algebra dimension (1+2s)²+2. In particular one mark gives 11 dimensions, and two give 27. This is the same Paley quadratic-residue split used in the [Golay work](../paley_golay_moore_apery_k3_20261207/README.md), now measuring which operators the marks can synthesize rather than which binary codes they recover.

For a strongly regular connected Moore graph there are two nonconstant eigenspaces, and both projectors have constant diagonal: they are polynomials of degree two in A, with diagonals of I,A,A² equal to 1,0,d. In this setting there is always a set of exactly the larger multiplicity's number of marks that spans both spaces simultaneously. To prove it, for each eigenspace take the coordinate matroid of its **orthogonal complement**, of rank n−m. Any coordinate subset X has rank at least (n−m)|X|/n in that matroid: the compressed orthogonal projector has this trace and eigenvalues in [0,1]. Apply [Edmonds' matroid intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173) to the two complement matroids. Every rank cut is at least the smaller of their total ranks. Thus they admit a common independent set of exactly that smaller rank, and its complementary coordinates span both original eigenspaces. The one-dimensional constant space is automatically spanned by any mark. The exact minimal counts are **5 for Petersen, 28 for Hoffman–Singleton, and 1,729 conditionally for degree 57**. Therefore the 56 marked local slots are far below the budget for reconstructing the entire operator algebra by vertex marks alone.

## 5. A stress test: even a full square can forget both geometric readings

For binary circulants write coefficients as functions on Z/n. In the group-algebra splitting Q[C_n]≅∏_(d|n)Q(ζ_d), the equation B^r=A^r restricts independently on each nonzero Fourier component to B_d/A_d being an r-th root of unity in that cyclotomic field. A zero component stays zero. This is a precise phase description; binarity ties the component choices back together.

If gcd(r,n)=1, the integer power uniquely determines every binary circulant. For odd r the permitted root order (dividing 2d) must be one. For even r, n is odd; remove the odd factor of r first using the same argument over Q, then reduce the remaining 2-power equality modulo 2. Frobenius acts by permuting offsets, so all bits return. This extends the [old prime-order recovery argument](https://github.com/eliottcassidy2000/math/blob/288f3a78a0f80b86d9fe3004618db61a862222ed/05-knowledge/results/circulant_tiling_product_recovery_20261202/README.md).

For n=2p, p odd prime, the square fiber is exactly the original and its translate by p, plus their complements if and only if the original is at half density (allowing repetitions). In the CRT chart the two slices x,y give Fourier channels a=x+y and b=x−y. At prime p each channel can change sign independently at its mean and at all primitive frequencies together. The mean of a is fixed by nonnegativity; negating only its primitive part sends a→2mean(a)−a. Its integrality requires integral mean, giving mean one except for the constant endpoint cases. For b, changing the relative sign at mean and primitive would similarly force integral mean, hence zero unless b is constant ±1. Thus b changes at most a global sign, precisely the half-turn. Complement accounts for the remaining a sign at half density. Burnside gives (2·4^p+3·2^p−binom(2p,p))/4 distinct squares, replayed as 33, 473 and 7,430 for n=6,10,14.

At n=8, the loop-free supports {2,3,4,6} and {1,3,4,5} have the **same exact integer square** [3,2,2,0,2,2,3,2], yet 824 and 1,040 directed Hamilton paths. The two order-nine spine-tiling readings are (lower,upper)=(2757,2581) and (2755,2621), so even the full two-step count loses both readings. Reading the square and cube together recovers a complex circulant: each Fourier value λ is λ³/λ² when nonzero and zero otherwise. Thus the third-step read repairs what the second-step count cannot. Over F₂ repeated squaring has a different loss: at n=2^a m with m odd and after j squarings, offset fibers have size 2^min(a,j), the exact rank is n/2^min(a,j), and one must mark all but one original bit per fiber.

### Related clock replay

The [consecutive-order codec](https://github.com/eliottcassidy2000/math/blob/36ec6c0942763808727c21bf0bdc71722d0ff1d4/05-knowledge/results/session89_consecutive_tournament_pairs_20261028/history/REPAIRED_SQUARE_CODEC.md) has different stage sizes from the equal two-sheet codec. One physical +1 shift reads as a long-chord tournament with count 2^n+1 on its larger sheet and a gap tournament with generating function (1−x²)/(1−x−x²−x³) on its companion. In the gap chart the only backward arcs are adjacent. Any directed cycle traverses each backward edge across every cut in its span, and closes with a single forward arc. Disjoint odd intervals then contribute two each by [Rédei–Berge](https://arxiv.org/abs/2307.05569), giving the stated recurrence. This is another example where the same matrix data supports distinct observables.

Run the replay for mixed differences in two characteristics, the closed block determinant, optimal marks in known Moore graphs, and the exact circulant collisions.
