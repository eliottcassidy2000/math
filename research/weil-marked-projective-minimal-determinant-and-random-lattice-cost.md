# Finite marked projectivities: exact determinant cost and typical frame height

The [global determinant-squareclass test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9aaa6f7752e351c9d0aac463f0aef6e184cecf0d/sources/split-witt-determinant-squareclass-global-compatibility.md) prices a determinant mark alone. Prescribing local *frames* also fixes an integral image lattice at each measured prime. Those lattices glue by CRT, and the remaining frame data are determinant-one congruences. The resulting determinant is minimal; the minimum basis height of the glued lattice has a uniform random tail.

## Exact determinant and arbitrary finite precision

Fix a signed squarefree integer D≠0. At each of finitely many measured primes p suppose a projectivity in PGL₂(Q_p) has determinant class D. Normalize any representative B_p to have integral entries, at least one a unit. This gives Smith exponents (0,d_p), with d_p=v_p(det B_p)≥0 independent of the choice of primitive representative. The image L_p⊂Z_p² is also independent of that choice, since the scalar ambiguity is now a unit. The parity of d_p is ε_p=v_p(D). Put

    N=|D| ∏_(measured p) p^(d_p−ε_p),       T=sign(D) N.

At unmeasured primes dividing D choose any local cyclic image lattice of index p; at every other unmeasured prime use the full lattice. Then there exists a primitive integral matrix of determinant **exactly T** agreeing with the measured projectivities to any prescribed finite right-congruence precision explained below. No other primes enter its determinant.

Indeed L={z∈Z²:z∈L_p at all the relevant primes} has index N and cyclic quotient, by CRT and the local Smith data. Choose an oriented Z-basis matrix G₀ of L with det T. Since T and D differ by a rational square, T/det B_p is a square unit. Rescale B_p by its square root to obtain C_p with det T and the same image. Then U_p=G₀⁻¹ C_p∈SL₂(Z_p). For any p-adic precision p^m_p, prescribe U≡U_p mod p^m_p. Congruence in these coordinates means that G₀⁻¹G and G₀⁻¹C_p have the same action modulo p^m_p on the fixed image-lattice frame. Hence G=G₀U approximates C_p and its projective action to arbitrarily fine precision. The determinant and all image lattices are exact throughout, not merely congruential.

Lift the local U_p by CRT to SL₂(Z/M), M=∏p^m_p, and then integrally using [Kamber–Varjú](https://ems.press/journals/jems/articles/14299722). Their bound gives U of height O(M² log(2M)); consequently G has height O(H(G₀)M² log(2M)). For existence alone, an elementary alternative is to lift a primitive first column: fix a nonzero integer representative a of its first entry, choose a lift c of the lower entry avoiding each prime divisor of a not dividing M (CRT), and use the original primitivity at primes common to a and M. Complete by Bezout and add a multiple of that column to the second column to hit its prescribed residue. Thus the quantitative input is not needed for realizability.

Conversely any primitive integral matching frame with determinant class D and real sign sign(D) must have determinant valuation d_p at each measured prime and at least ε_p elsewhere. Its absolute determinant is at least N, as claimed. For nonprimitive representative matrices one must first remove the gcd of all four entries; otherwise even valuations can be introduced simply by scaling. The result is about finite-precision projectivities in a prescribed determinant class, not simultaneous exact equality with arbitrary Q_p matrices.

## The cyclic lattice budget

There is one congruence ax+by≡0 mod N with gcd(a,b,N)=1 defining L, because its quotient is cyclic. Explicitly, let h=gcd(a,N) and t≡−(a/h)⁻¹ b mod (N/h) in the interval [0,N/h). A basis is (N/h,0),(t,h), with an orientation sign if needed. So H(G₀)≤N is always possible, and the linear factor N is necessary for some prescribed image lattices: Z⊕N Z requires one basis vector with nonzero second coordinate of absolute value at least N.

In contrast choose a uniformly random cyclic index-N sublattice, by choosing independent uniform primitive projective linear forms modulo p^k at the prime powers p^k exactly dividing N. There are p^k(1+1/p) such forms at each prime power, hence N∏_(p|N)(1+1/p) lattices. Let λ₁ be the length of its shortest nonzero Euclidean vector. For any fixed primitive integral vector v and integer d≥1, the probability that dv belongs to L is

    P_N(d) = ∏_(p^k∥N, v_p(d)<k)
              [p^(k−v_p(d)) (1+1/p)]⁻¹ .

In fact an integral unimodular change sends v to e₁, and at a still-visible precision one uniform projective form out of p^(k−v_p(d))(1+1/p) annihilates it. Reduction to this precision is uniform. All primes where v_p(d)≥k are automatic.

Counting primitive vectors of length≤R/d by O((R/d)²) and summing gives Pr(λ₁≤R)≪R²/N uniformly. The key that removes any divisor or logarithmic penalty is the exact identity

    sum_(d≥1) N P_N(d)/d² = ζ(2).

For p^k∥N the local factor of the left side is

    (1+1/p)⁻¹ Σ_(0≤s<k) p^(−s) + p^k Σ_(s≥k) p^(−2s)
      = (1−p⁻²)⁻¹,

the same as for p∤N. A shortest vector v is primitive within the lattice and extends to a basis. Slide the second vector along v so its parallel component is at most |v|/2; its perpendicular component is N/|v|. The second vector has length ≥|v|, so |v|²≤2N/√3. Consequently the basis height is O(N/λ₁), and, for t≥1,

    fraction of cyclic image lattices with no basis of height O(t√N) ≪ t⁻²,

with absolute constants. The estimate is uniform in N, with no random assumption on the precision-M frames inside these lattices. It gives a typical bound O(t√N M² log(2M)) for those general congruence data rather than the worst-case HNF prefactor N.

## Exact carrier and transfer

For D=6 prescribe d₂=3,d₃=1,d₅=2 and the local kernel equations x+3y=0 mod 8, y=0 mod 3, 2x+y=0 mod 25. CRT gives (a,b)=(177,451) mod 600, so G₀=[[200,111],[0,3]]. Take U=[[1,7],[11,78]]; it has determinant one and residues [[1,3],[3,2]] mod 4, [[1,1],[2,0]] mod 3 and [[1,2],[1,3]] mod 5. Their simultaneous integral frame is [[1421,10058],[33,234]], primitive with determinant 600=6·10². The squarefree carrier det=6 is impossible at these three local Smith lengths.

The [integral quartet gauge card](https://github.com/eliottcassidy2000/abstract-structures/blob/48c431cb289157f0dd1dac8862b2789df8eb3df7/abstract-concepts/split-witt-six-mark-integral-bases-and-gauge-bit.md) explains why valuation parity is not the full marked frame. The [two-anchor valuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/9eab8c8466507bcd1c64fdc76e10e45ddd902b38/abstract-concepts/witt-two-anchor-cross-ratio-tree-loss.md) identifies the unframed split data separately. The same local factor 1+1/p appears in the [moving-mark correction law](https://github.com/eliottcassidy2000/math/blob/a5e25202afc0eba3fe193bde574772a81d2b5f5b/research/frobenius-witt-moving-point-adelic-correction-distribution.md), but here it counts cyclic lattice directions, and the identity above is an exact cancellation, not a relationship between the two distributions. We do not claim an absolute shtuka or a global Frobenius comparison.
