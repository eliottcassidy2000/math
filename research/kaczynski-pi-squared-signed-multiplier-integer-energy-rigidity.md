# Squared signed-trinomial multiplier rigidity: exact integer-energy lift

2026-12-22. Extends [Euler's 91/8281 result](https://github.com/eliottcassidy2000/math/commit/6fe5989338be1395a9925e8a1d28bd1c1e6edaa3) from one carry graph to every two-lag signed trinomial. This is an unconditional theorem about arbitrary tails, not a proof about pi alone.

## General theorem

Let B>=3 be an integer base, let P in Z[z] be a nonmonomial polynomial with P(1)=1, and k>=2. Suppose the sum of the positive coefficients of P^k is strictly less than B-1. Put M=P(B). Fix adjacent digits j,j+1 in base B.

If a real x and M^k x both eventually have only digits j,j+1, then x is rational. In fact their common late binary tape u obeys

    (P(S^{-1}) P(S)-1) u=0

at every sufficiently late index (S is the forward shift). Its period divides the lcm of the orders of the roots of unity in this Laurent polynomial. Conversely, any binary tape eventually satisfying that recurrence gives an adjacent-digit tail that stays adjacent-digit under **every** nonnegative integer power M^r.

Proof of the arithmetic-to-integer step. Shift x and M^k x by one common sufficiently large power of B and take fractional parts. Write x'=j/(B-1)+sum u_i B^{-i}, y'=j/(B-1)+sum v_i B^{-i}, both tapes binary. M^k is 1 mod B-1, so

    sum [(P(S)^k u)_i-v_i] B^{-i}

is an integer: the omitted leading terms of shifts are integers. If H is the positive coefficient mass of P^k, its negative mass is H-1 since P(1)=1. Thus each discrepancy has absolute value <=H<B-1. Its total absolute sum is <=H/(B-1)<1 and a first nonzero digit cannot be cancelled by its tail (whose relative absolute size is <=H/(B-1)). All discrepancies are zero.

## Integer energy, not enumeration

Take u^(N) to be the finite-support sequence retaining u_1,...,u_N and zero elsewhere on Z. Let T=P(S), A=T* T for the bilateral shift, and use the real l2 inner product. T is normal and commutes with T*. The exact identity

    ||T^k u^(N)||² - ||u^(N)||²
      = k sum_i (Tu^(N))_i ((Tu^(N))_i-1)
        + sum_{r=0}^{k-2} (k-1-r) || T^r (A-I)u^(N)||²

follows from t^k-kt+k-1=(t-1)^2 sum_{r=0}^{k-2}(k-1-r)t^r, and sum Tu^(N)=sum u^(N)=||u^(N)||². Every summand on the right is nonnegative INTEGER, including z(z-1) for all integer z (not just nonnegative z).

In the interior, T^k u^(N) is the binary tape v. Outside the input interval and within k deg P of its endpoints, only boundedly many values differ from the actual tape. The sum of T^k u^(N) is exactly sum u^(N); consequently the left side is sum_i (T^k u^(N))_i((T^k u^(N))_i-1) and is bounded independently of N. For every interior i, (A-I)u^(N) agrees with the actual local expression. The coefficient k-1 of its squared norm is positive. Hence only finitely many nonzero integral residuals occur on the infinite tape. Likewise Tu is eventually binary. No assumption about density, stationarity or randomness.

The extreme coefficient of P(z^-1)P(z)-1 is nonzero (product of the first and last nonzero coefficients of P). Multiply by a monomial to obtain an ordinary nonzero polynomial with nonzero extreme coefficients. A recurrence with such a leading coefficient determines the next bit from a fixed finite history. On the binary alphabet a finite deterministic state must eventually repeat, so u is eventually periodic. On its periodic part the finite Fourier transform is supported at the roots of unity where P(z^-1)P(z)=1. This gives the claimed period bound.

Conversely, if a binary tape eventually solves the recurrence, it is eventually periodic by that same argument. On the repeating cycle A u=u. Thus ||T^r u||²=||u||² and sum T^r u=sum u for every r>=0, using the finite cyclic shift. Since all coordinates are integers, sum (T^r u)_i((T^r u)_i-1)=0 forces every coordinate binary. Arithmetic evaluation gives the required tail for M^r x, even when the coefficient bound for P^r itself no longer holds.

## Decimal application: two independent lags

For every 0<a<b, take P(z)=1-z^a+z^b and k=2. The positive coefficient mass of P² is at most 5, negative at most 4, so the decimal extraction condition holds. The rigidity polynomial factors exactly:

    z^b (P(z^-1)P(z)-1) = (1-z^a)(1-z^(b-a))(1+z^b).

Therefore x and (10^b-10^a+1)^2 x eventually using only 6/7 forces eventual period dividing lcm(a,b-a,2b). All subsequent multiplier powers then preserve the eventual tail. For a=1,b=2, the period divides 4 and the binary kernel consists of constants plus the four rotations of 0011, reproducing Euler's square result without a carry-graph search. More generally a=r,b=2r gives r independent four-phase lanes: each is either constant or antiperiodic under shift two. Exactly 6^r marked period-4r blocks. This includes 36 for r=2 and 216 for r=3, not just a numerical match.

For arbitrary a,b the exact periodic kernel is the binary subset of the Fourier space above; repeated cyclotomic factors do not introduce extra bounded modes, since the argument occurs on an actual finite cycle. Checked all 36 (a,b) with 2<=b<=9 by the independent finite de Bruijn constraint on P²: repeatedly prune incoming/outgoing dead states, and every remaining vertex has one predecessor and one successor. This confirms the no-branch structure; it is not needed for the proof.

For any irrational x, in particular pi, each of the infinitely many pairs {x,(10^b-10^a+1)^2 x} contains a number with infinitely many digits outside 6/7. This does not yet force x itself to be that number.

## Archive transfers

- [THM-744, exact sawtooth segment endpoints](https://github.com/eliottcassidy2000/math/blob/1b1b74c1c71bd7537df4ff6f58b8b853432b58ed/01-canon/theorems/THM-744-F-telescoping-refinement-of-Xi.md): retain the endpoint term instead of accumulating a per-segment absolute cost. Here cutting a bilateral comparison to length N costs only O(deg P) true endpoint entries, whereas the integer energy is nonnegative and counts all interior failures. Use only the corrected structural identity from that source, not its withdrawn numerical bound.
- [Signed affine tree potentials and square-sum/graceful closure](https://github.com/eliottcassidy2000/math/blob/1b1b74c1c71bd7537df4ff6f58b8b853432b58ed/05-knowledge/results/signed_affine_tree_labelling_20261019.md): unlike an unmarked quotient allowing an isolated root, the extreme coefficients here determine a unique next literal integer bit. The finite-state cycle thus certifies genuine closure in the original frame.
- [THM-217, marked domino transfer eigenmodes](https://github.com/eliottcassidy2000/math/blob/1b1b74c1c71bd7537df4ff6f58b8b853432b58ed/01-canon/theorems/THM-217-transfer-matrix-gk.md): boundary modes can survive when a dominant-eigenvalue approximation misses them. Here the exact normal-operator polynomial, including every Fourier mode, shows that every non-unit spectral component must disappear, not just the dominant one.

Possible transfer to Gilbreath: a finite-support integer energy whose sum is O(1) while each named bad interior cell contributes >=1 would force only finitely many failures. Absolute differences are nonlinear, so one would need a genuine comparison operator with the exact integer lift, not pretend that the XOR stencil supplies this energy.