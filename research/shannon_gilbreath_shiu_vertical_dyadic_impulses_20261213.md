# Shiu supplies marked dyadic impulses on every fixed vertical Gilbreath wall

Correction to the first version: the half-gap parity is the Pascal trace **one tick later**, not its time difference. The original phase-zero full-block assertion is withdrawn. The phase-marked results below and the corridor consequence hold. See the independent [phase-rank correction](https://github.com/eliottcassidy2000/math/commit/ef8f1554b7759f2f7cc3a1421ed7a9d80e0af758).

Let q_i be the consecutive odd primes from q_0=3, D be adjacent absolute differences, and h_i=(q_(i+1)−q_i)/2. Fix column i so its height at time t is (D^t h)_i, and write b_i(t) for its parity. Subtracting one from the starting half-gaps changes only time zero.

**Theorem.** For every fixed i and dyadic P=2^s, both of these tapes are not eventually periodic:
- the terminal-phase samples b_i(Pj−1), j≥1;
- the shifted block XORs sum_(r=0)^(P−1) b_i(Pj+P−1+r) mod 2, j≥0.

Both values recur infinitely often on each of these two specific marked tapes. This differs from [the existing Shiu annular result](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165) for the moving finite right flank.

## Opposite prime strings after dyadic decimation

Set c(n)=(q_(i+n)−1)/2 mod 2 and let S shift n forward. [Shiu, *Strings of Congruent Primes*](https://doi.org/10.1112/S0024610799007863) gives arbitrarily late consecutive runs of either prime color of every length. Thus every decimated color tape a_l(k)=c(Pk+l), at any fixed offset l, is not eventually periodic: it retains arbitrarily late, arbitrarily long runs of both colors.

Reduction of D modulo two is I+S, so b_i(t)=[(I+S)^(t+1)c](0). The terminal sample b_i(Pj−1) is the jth entry of Ta_0 by Lucas, where T is the binary binomial transform. For the shifted full block use
```
sum_(r=0)^(P−1) (1+S)^r = S^(P−1)
```
in F2[S]. That shifted block read is therefore [(1+S)^(P(j+1))S^(P−1)c](0), the (j+1)st entry of Ta_(P−1). The generating function for Ta is (1−z)^−1 A(z/(1−z)), so T preserves rationality in both directions (it is an involution). Rational series over a finite field are exactly eventually periodic coefficient tapes. Neither read is eventually periodic.

If an inspected read agrees with a constant for all transform indices J through N−1, the first N transformed bits agree with a constant tape plus a prefix supported below J. Inverting T gives, from index one onward, a tape of period at most the smallest power of two at least J: the inverse of a constant is supported at zero, and for a prefix use Lucas on each column. Two opposite sampled-color runs of that period length, from index one onward and before N, are therefore already a finite certificate against a constant output on the requested window.

By contrast phase-zero full blocks sample the transform of the seam changes c(Pk+P−1)+c(Pk+P). Long homogeneous runs of both colors alone do not force that phase live. The shifted block above instead telescopes a whole P spatial phases to a difference on one decimated color tape. [Cauchy's unshifted selector result](https://github.com/eliottcassidy2000/math/commit/c2f812dc780a14b90ae67a87937cd343255e49d7) gives the exact unshifted limitation.

## Transfer to the staircase

Combine P=1 with [binary-wall corridor retirement](https://github.com/eliottcassidy2000/math/commit/620d652bf702ac59e93de2bbac27621f61587e37) or [sharper cap propagation](https://github.com/eliottcassidy2000/math/commit/dc108d5c07f4cda1da75f1ebd7d1ee13e357fb7b). On the actual prime triangle, if any fixed column is binary from some time T onwards, then every column to its left is eventually binary. Take M to be the largest height in the finite corridor at launch; no uniform prime-gap cap is needed for this qualitative result. Also any eventually binary vertical trace is nonperiodic. The missing input is a true binary wall or a sufficiently strong height bound for one. There is no claim about bounded temporal zero runs or the stronger slope 3t≤i.
