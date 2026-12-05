# The first 99% Fibonacci return under the Euler gcd law

Let Q be the Fibonacci matrix, Π(m) its order mod m, and G the limiting gcd of two integers taken uniformly and independently from a growing box. Thus Pr(G=m)=1/(ζ(2)m²). Put H_t=gcd of the entries of Q^t−I. Then
    Pr(Π(G)|t)=σ_{−2}(H_t)/ζ(2).
An exact-period probability follows by Möbius inversion in t. For the weight 18 log(m)/(π²m²), use −3/ζ(2) times the derivative at s=2 of σ_{−s}(H_t), and apply the same inversion for exact periods.

Cayley–Hamilton gives, for t=2k, H_t=L_k if k is odd and H_t=F_k if k is even. In the even-k case Q^k−Q^(−k)=F_k(2Q−I), a primitive matrix factor. At odd t, a return modulus divides 2 by the determinant, hence H_t is 2 if 3|t and 1 otherwise. This is also [A210209](https://oeis.org/A210209), the gcd of all sums of t consecutive Fibonacci numbers: the window sums follow the Fibonacci recurrence and their first two values are F_(t+1)−1 and F_(t+2)−1, whose mutual difference is F_t. Their gcd is therefore exactly H_t. The same statistic measures global simultaneous Fibonacci recurrence and universal divisibility of consecutive sums.

## Exact threshold results

The first times for coverage at least 90%,95%,97%,98%,99% are 24,120,240,720,5040. At 80 and 240, the periods of 105 and 210, the coverage is approximately 72.3184469% and 97.7860257% (both contents completely factored). At 5040 the coverage lies between 99.312272% and 99.312284%. This is independent of 5040 being the 19th shared divisor and abundance record and the modal time among the divisors of 293318625600.

Here is a short independent replay needing no large integer factoring. For each t≤5040 build H_t from Fibonacci integers, and take all primes p≤1000. The missing-prime product ∏_(p∤H_t)(1−p^−2) is an upper bound for coverage, since the p-adic gcd exponents are independent. At the target times the factors p^e∥H_t for p≤1000 give the exact rational lower bound (6/π²)∏_(p≤1000)(1+p^−2+...+p^−2e). These upper and lower tests settle every target, except that 240 and 480 need a sharper upper bound for the 98% test. Use primes through 30000 at those two times and at 5040 to refine the interval. If the remaining unfactored part is R, the number k of unseen distinct primes is at most floor(log_30000 R), checked by integer powers. The unknown factor is between 1 and (900000000/899999999)^k. At 240 the remainder is 1; at 480 k≤2 gives an upper bound below 97.849%; at 5040 k≤99 gives the quoted interval. Comparisons use integer cross-products and π between 314159265358979323846/10²⁰ and 314159265358979323847/10²⁰ (Machin identity and alternating arctangent series).

For 99% specifically any candidate must be a multiple of 240: omitting even one of 2,3,5,7 loses at least p^−2>1%, and their periods are 3,8,20,16. All twenty earlier multiples of 240 are ruled out just by missing primes ≤229. For the winning lower bound it suffices to include 2⁵,3³,5,7²,11,13,17,19,23,29, which divide H_5040 and give over 99.06%.

## Two selections the return test makes

- H_14=29, H_16=21, H_18=76. The exact-period fibers are {29}, {7,21}, {19,38,76}. The middle is literally the Chan–Pak gap set; this is a set equality under the clock, not a reduction of one problem to the other.
- H_22=199 and H_28=377=13·29, for the two 25±3 numerators. The return events meet only at modulus 1. The exact fibers are {199} and {13,377} (29 returns already at 14). Requiring both moduli to divide one larger modulus gives new product moduli and lcm times: 199·29 has period 154, and 199·13 and 199·377 have period 308.

One separate exact compatibility result: among d|105, the full Fibonacci time 80 requires both 5 and 7, and the 4/9 odd-modulus translation together with the −29/16 quadratic requires d coprime to 6. Thus 35 is the unique shared full-clock modulus. The full-period divisors of 210 must include 2, so none supports both rational maps in these coordinates. One must retain separate registers.

## A large-coverage schedule with fewer unnecessary integers

For integer B≥5 put T_B=2·lcm(1,…,B+1). Every Π(p^e) for p^e≤B divides T_B. For odd p≠5 use the order bound p−1 or 2(p+1) and the lift factor p^(e−1), coprime to p±1, so each required prime power fits. At 2 use the bound 3·2^(e−1); at 5 use 4·5^e. This gives the exact union bound
    Pr(Π(G) does not divide T_B) ≤ Σ_p p^(−2(floor(log_p B)+1)).
The correction is an upper-bound construction, not an assertion about the asymptotic optimum. It needs lcm only through B+1, not 4B.
