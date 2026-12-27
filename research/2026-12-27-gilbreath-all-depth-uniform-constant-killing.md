# Uniform O(d q^2) killing horizon for the signed Gilbreath register

Consider the nonzero-constant branch: q odd prime, a run of row-d
differences divisible by q, d>=3, with a nonzero common residue c
in row d-1. Set m=d-2. Retain all m sign bits in each column (even
when a residue vanishes), and the rightmost lower-difference
register x,a_1,...,a_m. The update is

    a_m'=a_m+epsilon c,
    a_j'=a_j+sigma_j a_(j+1)'  (j=m-1,...,1),
    x'=x+a_1'.

If the input row consists of primes greater than q, x=0 is forbidden.
Then for absolute constants C,eta>0, **every block of
T=ceil(C(d-1)q^2) columns has at least eta killing probability** in
the uniform sign experiment, uniformly in initial register and even
conditional on EVERY lower sign sigma_j in that block. Consequently
the number of legal length-L full sign words is at most

    2^((d-2)L) (1-eta)^floor(L/T).

This improves the block scale of the all-depth entropy fence from
O((d-1)q^2 log q) with killing probability 1/(2q)
to O((d-1)q^2) with an absolute killing probability. It does not
assume the actual prime comparison signs are random and does not
bound the length of a deterministic admissible prime run.

## Nonzero innovation coefficients under arbitrary lower signs

Freeze all lower signs for the horizon. The final x is a linear
function over F_q of the independent top signs. Its backward
covector w=(1,w_1,...,w_m) evolves, upon prepending a column,
by w'_j=w_j+sigma_(j-1) w'_(j-1), with sigma_0=1.
The coefficient of that column's innovation epsilon c is c w'_m.
Indeed the bottom-to-top triangular correction makes the contribution
of the new top difference exactly the updated coefficient w'_m.
If that coefficient vanished m+1 consecutive times, consecutive
zeroes force zeroes of w_(m-1) on the corresponding m times by taking
differences, then one level lower, eventually forcing w_0=0,
contrary to w_0=1. Therefore among any t consecutive innovation
times there are at least R=floor(t/(m+1)) nonzero coefficients.
This holds even conditional on any preceding register.

## Fourier mass: sum modes, not the maximum mode

For the position after t steps write its top-sign-dependent part
as sum beta_j epsilon_j with at least R nonzero beta_j. For
R>=1, Fourier inversion over F_q and Holder's inequality give

    max_x |Pr(x_t=x)-1/q|
      <= (1/q) sum_{u!=0} prod_{j=1}^R |cos(2 pi u beta_j/q)|
      <= (1/q) sum_{u!=0} |cos(2 pi u/q)|^R.

The last line is the crucial improvement: each nonzero beta
permutes the Fourier indices, so Holder with all exponents R
bounds the sum by the same single product norm, rather than q
times its largest nontrivial entry. Since q is odd, u->2u
permutes residues and |cos(2pi u/q)|<=exp(-c ||2u/q||^2).
Thus the sum over u!=0 is at most

    C q/sqrt(R)        for R>=1,
    C exp(-c R/q^2)   for R>=q^2,

by comparison with a discrete Gaussian sum. It follows that for
any t>=0, the max transition position mass from any initial register
is <=1/q+C sqrt((m+1)/(t+1)), adjusting absolute C for short t.
For t>=H=ceil(C0(m+1)q^2), choosing the absolute constant C0 large,
each final position has probability between 1/(2q) and 3/(2q).
All these bounds are uniform in the fixed lower signs, and in
the entire initial register.

## Constant killing using overlaps of hit events

Take T=2H. Let Z count visits x_t=0 at times H<=t<2H in the
unrestricted sign walk. Its mean satisfies H/(2q)<=E Z<=3H/(2q).
For two hit times separated by s, after conditioning on the whole
register at the first hit the second position hit probability
is bounded by 1/q+C sqrt((m+1)/(s+1)) from the preceding lemma.
Summing gives

    E Z^2 <= E Z * [1+2 sum_{s=1}^{H}(1/q+C sqrt((m+1)/(s+1)))]
           <= E Z * C1 (H/q + sqrt((m+1)H)+1)
           <= C2 (E Z)^2.

The last step uses H proportional to (m+1)q^2. By Cauchy-Schwarz
(aka the second-moment hitting bound), Pr(Z>0)>=1/C2=eta.
This is a uniform physical killing event at some time in the block,
not simply a uniform final-coordinate distribution. It holds for
every frozen lower-sign history. Apply it successively to independent
blocks of top signs, conditional on the current register and all
lower signs; then sum over the possible lower-sign words. This
proves the claimed legal-word entropy bound for every depth.

## Scope and structural contrast

At depth 3 a stronger two-scale integrated-walk estimate yields
a first-order killing rate asymptotic to 1/q. The result here is a
robust all-depth bound with arbitrary prescribed lower signs, so
it is not asserting that sharper constant uniformly. The
degenerate c=0 branch does not have nonzero innovations and must
be treated separately. Moreover the actual prime array contributes
one deterministic sign word, not a uniformly sampled one; a
small admissible language is not a length exclusion theorem.

The transfer is the same named-register discipline as the
[finite-prefix Collatz observer](https://github.com/eliottcassidy2000/math/commit/9489629ffdd8b9fb29a0f4e2ce6af717b4d68aad):
use a reference sign measure to count all syntactically eligible
words, but do not infer physical prime randomness. Here the
new step is a summed Fourier envelope and a second moment of
actual forbidden-residue visits, preserving short-return
dependencies under arbitrary lower-sign forcing.
