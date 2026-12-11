# When the repeated Gaussian palette can attain every prime minimum at once

This sharpens Gauss's prime-by-prime lower envelope and is complementary to Euler's general optimization hardness. For a single Gaussian binomial and any repeat R>=2, **at most two periods need to be tested** to decide whether the product of the individual prime lower bounds is attained. This does not decide the unconstrained minimum when the bounds are incompatible.

Write S for the cyclotomic support. For each p dividing the ordinary binomial, let E_p be the set of positive e with p^e in S, and h_p the length of its initial consecutive run starting at 1. The local minimum is R|E_p|-h_p. For p not dividing the ordinary binomial it is zero.

## Exact equality levels for the identity chain

If E_p is nonempty, its identity-sector cost takes its minimum only at h_p, with exactly one exception. In the exceptional case R=p=2 and E_2={2,3,...,s+1} for s>=1, the equality levels are 0 and s+1.

Indeed selected moves lower the cost by the lower missing degree b>=1. Consider a positive gap followed by a selected run of length s. Use Gauss's notation: C is the new missing degree, a the number of future selected stages counted before the gap (including the run), and P the already-selected lower degree. The change from before the gap to the end of the run is
\[
 (Ra-2s)C+s(C-b)+g(R-1)P.
\]
This is (Ra-s)C-sb+g(R-1)P after expansion, obtained by summing the exact clock step. Each term in the displayed expression is nonnegative: a>=s, C>=b. Equality requires R=2, a=s, C=b and P=0. The last condition means this is the first selected run, hence the gap starts with positive level 1, b=1, and C=b requires p=2 and gap length 1. Between run endpoints the increase and decrease cannot attain a new minimum; a final missing tail strictly increases after any selected stage. The initial run before the first positive gap decreases by one each time, starting from R|E_p|.

## Joint attainment

Form m0=product p^h_p. Only in the exceptional repeat-two case also test m1=2^(s+1)m0. For either candidate, for each p and each nontrivial tame d dividing the prime-to-p part of the candidate, check:
\[
 \{e\ge0:dp^e\in S\}\ne\varnothing
 \quad\Longrightarrow\quad
 dp^e\in S\quad(0\le e\le v_p(m)).
\]
This is exactly Gauss's zero-cost test for a nonidentity sector. Prime divisors outside the ordinary binomial are not needed: if a joint attaining period includes such a prime, removing its power only deletes tame sectors at the other primes. At that prime it deletes lower levels from a test that was already passing, and its identity sector is empty. Iterating gives one of the candidate periods. Only primes dividing the lcm of S need checking, and the tame indices to test can be read straight off S.

## Complete family: two slots

For a>=3, the two-slot Gaussian coefficient attains all the primewise minima simultaneously **if and only if the even member of {a-1,a} is a power of two**, for every R>=2. Write that even member as E and the odd member as O. The support consists of the indices d>1 dividing E or O, with 2 deleted, since (E,O)=1 and the quotient is the product of the two quantum integers divided by [2]. The first candidate is oddpart(E) times O. If oddpart(E)>1, any odd p dividing O sees a nonempty tame sector at an odd prime d dividing E, where dp is missing. So the first candidate fails. The exceptional second candidate, when present, fails anyway: at any p dividing O the tame conductor 4 is selected and 4p is missing. When E is a power of two, the first candidate is O; at odd p dividing O, all active nontrivial tame sectors from O are filled to the required height; at 2 and at other primes not dividing O, any active tame conductor d>1 already lies in the support. The criterion passes. Thus the first two-slot failure is [6 choose 2]_q (clock 15 is individually forced at 3 and 5, but cannot erase the mixed contact).

A finite support replay through a=100 yields 218 jointly attaining labeled pairs (a,b) among 4,950 for R=2. The test concerns attainment, not the Gaussian support's global optimum when there is no common period.
