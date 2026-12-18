# Two exact syndromes for odd Mersenne pair reports

Let m≥3 be odd, N=2^m−1 and M=N+2. Use the unit doubling clock on Z/N, write d_i=2^i for 0≤i<m, and index a marked pair by its end s: its endpoints are s−d_i and s. Let A be the integer incidence matrix from progression copies to pair reports, with one column for each marked midpoint and step. The results below concern signed integral incidence, not the positivity of a packing.

## Complete lattice test

For an arbitrary integral pair report E, define D(E) by XORing the two endpoints of every odd entry E_i(s); and define P(E)=Σ_i (−2)^i Σ_s E_i(s) mod M. Then

    E ∈ A Z^(mN)  iff  D(E)=0 and P(E)=0.
    coker(A) ≅ (Z/2)^(N−1) ⊕ Z/M.

To see this, perform the backward elimination in the [rainbow interval proof](./cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md). Its return equation for arbitrary E is (2I+J)G=R, where

    R = Σ_i (−1)^i Σ_(j=0)^(d_i−1) T^j E_i.

Here T shifts by one and J takes the sum as a constant vector. The sum of R must be divisible by M, fixing the candidate sum of G as q=(ΣR)/M. Then G=(R−q)/2 is integral exactly when R mod 2 is constant: because M and N are odd, q and that constant have the same parity. Ordinary backward substitution recovers integer values in every other layer. The shift derivative of R mod 2 is the parity at the two endpoints of each half-open interval (s−d_i,s], with the same indexing used in D. Thus the constant condition is exactly D=0 and the sum condition is P=0. E_0 alone lets R range over all integer vectors; the parity derivative covers the even-sum binary vectors. Adding twice a unit vector to R changes its total by 2 and keeps its parity derivative, so the two syndrome components are jointly onto.

## One wrong ±1 report is located and corrected; the first invisibility is a progression

A single unit error gives its two named endpoints in D. These uniquely specify the report: no two of the d_i are equal up to sign mod N for m≥3. Its sign follows from P, because the positive and negative values of the unit (−2)^i are distinct modulo odd M. Two distinct unit errors cannot go undetected because their endpoint pairs do not cancel.

More precisely, a pattern of three distinct unit errors is invisible **only** if the three sites are the three reports of one progression, all increased together or all decreased together. Indeed, for three distinct edges to have empty binary boundary they must form a triangle. The oriented step sizes on a triangle add to a multiple of N. If their signs differ, up to reversing the triangle the expression is a+b−c: the zero case gives equal powers a=b and c=2a; the +N case requires a=b=2^(m−1), c=1; −N is impossible in that orientation. Both cases give a progression, the latter across the doubling seam. If all oriented signs agree, the sum must be N (three step lengths sum to less than 2N); this requires the binary popcount of N to be at most three, so occurs only at m=3, with lengths 1,2,4. Those extra triangles have nonzero P: every signed sum of 1,2,4 is odd and has magnitude at most 7, less than M=9.

On an ordinary progression the report weights in P are w,w,−2w, with w=(−2)^i a unit mod M; the charge vanishes only for three equal error signs. Across the seam the weights are 2^(m−1),2^(m−1),1; the only sums divisible by M are ±M, again all signs equal. This proves the classification. Exact regression enumeration at m=3,5,7 gave respectively 35,155,889 endpoint triangles and 21,155,889 supports surviving the phase test, each with the two uniform signs.

## What the two parts remember

The parity part is an endpoint check on the named staircase intervals, like taking the boundary of a Rule-90/Young-diagram row. It forgets the sign and in the first clock also misses fourteen non-progression triangles. The weighted odd part supplies exactly what is lost for this small-fault problem. Conversely the odd sum alone forgets spatial location entirely. This gives a marked-register example in which a geometric boundary and one scalar are exactly complete for integer lifting, but neither is a positivity test. It does not transfer to actual prime or Collatz trajectories.
