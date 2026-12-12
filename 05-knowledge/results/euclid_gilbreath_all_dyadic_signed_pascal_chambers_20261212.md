# Signed endpoint shortcuts exist at exactly the dyadic depths

Let (Dx)_j=|x_{j+1}-x_j| and (Ex)_j=|x_{j+2}-x_j|. Building on the [signed depth-four chamber classification](https://github.com/eliottcassidy2000/math/commit/42eed691a7d34206706f6ccbef0184968050fa7e), there are strict open chambers of positive inputs where
\[
 (D^{2^k}x)_j=|x_{j+2^k}-x_j|
\]
simultaneously for every permissible j and k. There is an explicit integer representative at every finite length and one bounded positive real sequence realizing every scale at once. At non-dyadic positive depth there is no nonempty open chamber with an endpoint-only identity.

## Finite integer representatives

Take a power-of-two ambient length 2^m (take a prefix for any shorter requested length). For t from 0 to 2^m-1 set x_t=2^{rev_m(t)}, where rev reverses m binary digits. The key is not merely alternating comparisons at one or two strides. Every even-time row is an interleaving of a smaller absolute-difference row and its positive scalar multiple.

In fact write x_{2j}=u_j, x_{2j+1}=A u_j with u the m-1 bit-reversal template and A=2^{2^{m-1}}>max u. By induction every D^t u is strictly positive, integral and bounded above by max u. Consequently for each t the interleaving of D^t u and A D^t u is strictly zigzag: every odd site exceeds its even neighbors. Start at t=0. On a zigzag row y one has D²y=Ey because the middle value is an extremum in each triple. Applying E to this interleaving increments t, independently on both parity subsequences. Thus D^{2t}x is precisely that interleaving. Every odd row is strictly positive too, by strict zigzag. This proves the positivity induction, starting with the singleton (1). The endpoint identity at each dyadic depth follows inductively from the same identity for u, applied separately to both parity subsequences. All comparisons are strict, so continuity preserves the signed chamber in an open neighborhood.

## A bounded infinite sequence

Set epsilon_0=1/4 and epsilon_(i+1)=epsilon_i²/16, A_i=1+epsilon_i. For each i define a one-sided sequence
\[
 x^{(i)}_j=\prod_{k\ge0}A_{i+k}^{\operatorname{bit}_k(j)}.
\]
The product is finite at each j and uniformly bounded in j. Again x^{(i)} interleaves x^{(i+1)} with A_i times that sequence. We prove by strong induction on row depth d, for all i at once, that the row is strictly positive with ratio supremum/infimum at most 1+2epsilon_i. Its even row 2t is the interleaving of D^t x^{(i+1)} and A_i times that row.

For d=0 the product bound follows from sum_{k>=i}epsilon_k <= (64/63)epsilon_i and exp((64/63)epsilon_i)<=1+2epsilon_i on this range. For a positive tail row u with ratio r<=1+2epsilon_(i+1)<A_i, its scaled interleaving is strictly zigzag. The ratio of the interleaving is at most A_i r<=1+2epsilon_i. Its next absolute-difference row has entries (A_i-1)u_j and A_i u_j-u_(j+1), so its ratio is at most
\[
 (A_i r-1)/(A_i-r)
  =1+(A_i+1)(r-1)/(A_i-r)\le1+2\epsilon_i.
\]
The last inequalities follow immediately from epsilon_(i+1)=epsilon_i²/16 and epsilon_i<=1/4. For the even-row identity, apply D²=E to the preceding even row; E increments the smaller tail depth by one on each rail. This establishes the paired induction without assuming a uniform lower bound across times. The same successive rail splitting proves the endpoint identity at all dyadic depths on x^{(0)}. Strict positivity of all derived rows means every finite patch lies strictly inside its own signed chamber; we do not claim a single uniform perturbation radius on the infinite sequence.

## Why no other depths

On a strict chamber each absolute difference is a marked signed linear difference, so the depth-n endpoint coefficients are ±1. Reducing every matrix entry modulo 2 erases the signs and leaves Pascal coefficients binom(n,i) mod 2. An endpoint-only linear form on any open subset has all internal coefficients zero, so no interior Pascal coefficient can be odd. By Lucas, this happens exactly when n is a power of two (n>=1). Generic inputs in any open subset have strict comparisons because each comparison's signed expansion has a nonzero exposed endpoint coefficient; the possible equality hyperplanes form a finite union. This obstruction therefore applies to any open identity, not just the explicit chamber.

The construction gives genuine all-scale signed cancellation over the integers on finite inputs and over the reals on one infinite input. It does not assert these orientations for the actual prime-gap word. Exact integer replay with base 2 on all prefix lengths 2 through 65 checked 9,427 dyadic equalities and 45,760 strict outputs.
