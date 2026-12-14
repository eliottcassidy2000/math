# The Mersenne two-unit lane survives every finite prime wheel off the wall

Start with the atlas's [two-unit headroom test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-headroom-two-prime-wheel.md), the [small-prime factor gate](https://github.com/eliottcassidy2000/math/blob/fe09d92936329af061705d9665e653515912ac0a/research/gilbreath_two_tolls_bertrand_removes_small_prime_exception_20261214.md), and the [delayed-toll quadratic ramp](https://github.com/eliottcassidy2000/math/blob/33d8e584992ac0da8d47e1eec9f2f25530b9884a/research/weil_gilbreath_height_five_delayed_toll_and_white_run_20261214.md). The residual case G−1 a pure power of two has an exact obstruction to extending the wheel proof alone.

Let k>=3 be odd, M=2^k, G=M+1, and n>=2 with n=1 mod 105. Take the n+2 normalized top gaps

    (G,G, 1,1+M,1+2M,...,1+(n−2)M,(n−1)M).

This is the ordinary arithmetic ramp after the opening G,G, except that its last term was lowered by one. The second G pays one to cross the adjacent 1; then it pays zero to take the left G. The unperturbed prefix has row one (0,M,M,...) and row two (M,0,0,...), so the left boundary of every subsequent nonfinal prefix is M. On the last update its skipped right sibling is 1: the right parent's first row is (M,...,M,M−1), so its second row has only a terminal 1 and that 1 reaches the apex exactly. Thus the original G pays exactly two in total, at the first and final rows only, and the final height is G−2=2^k−1. Since the chosen parent is always strictly larger, this is the true provenance, not a formal route.

## Full prime admissibility

The prime offsets are 0, 2G and

    Q(j)=4G+2j+M j(j−1), for 0<=j<n, plus Q(n)−2.

For a prime ell>=11 the quadratic has at most (ell+1)/2 values, since its leading coefficient M is a unit; adding the three exceptions still uses fewer than ell classes. At 2 all offsets are even. At 3, since k is odd, G=0 and M=2 modulo 3; Q(j)=2j² and the early offsets add no class. At 5 the two possible M values are 2 and 3, for which the unions of the quadratic image and {0,2G} have respectively four and three classes. At 7 that union has at most six classes by the quadratic bound. The perturbed endpoint adds no residue at 3, 5 or 7, because n=1 mod 105 gives Q(n)−2=Q(0) at each. Thus all of these fixed finite tuples are admissible. If one invokes Dickson, one can also preclear intervening offsets using CRT and obtain actual consecutive copies of arbitrary prescribed length; no such unconditional large-copy claim is made.

Smaller actual test not using the sufficient congruence n=1 mod 105: for k=3,n=2 the successive primes 34613,34631,34649,34651,34667 give half-gaps (9,9,1,8), producing apex 7 via the second 9 and tolls (1,0,1). Direct trial division verifies the displayed primes and all intervening integers. This 7 is a bulk Gilbreath height, not the Chan–Pak count obstruction.

The oddness of k is forced by the opening doubled G modulo three; for these odd k, G is divisible by three, whereas the arrival is a Mersenne number. Existing small odd prime factors of G−1 close many anchored cases, but here G−1 has none. More local residue colors alone cannot prove expiry in this family. A wall proof needs the fixed initial prefix, a quantitative consequence of consecutiveness, or an independent height bound.

## Exact terminal phases and the remaining height-six lanes

For n>=7 the sufficient condition n=1 mod 105 can be replaced by the exact three-prime table:
- Modulo 3, n is nonzero.
- Modulo 5, if k=1 mod 4, n is 0,1 or 4; if k=3 mod 4 all n are allowed.
- Modulo 7, if k=2 mod 3, n is not 2; otherwise all n are allowed.

These are obtained by adding Q(n)−2 to the base image Q(F_ell) union {0,2G}; for n>=7 the unperturbed part already contains all Q classes at these primes. The allowed density is the product of the three factors. This is an exact classification of admissibility for the template, not an asymptotic occurrence frequency.

The same geometry also gives both remaining source-six models off the wall. Take

    (6,6, 2,6,10,...,2+4(n−2), 2+4(n−1)−d),   d in {1,2}.

The first skipped gap is 2, the intervening plateau has height 4, and the last skipped value is d; the final apex is 4−d. Its prime offsets are 0,12, Q(j)=24+4j² for 0<=j<n, and Q(n)−2d. For ell>=11 the image plus three exceptional sites cannot fill the wheel. At 7 the base set is {0,3,4,5}; one more never fills it. At 3 and 5 the base sets are {0,1} and {0,2,3,4}, respectively. For d=1, n=0 mod 15 works; for d=2, n=1 mod 15 works. Again 2 is automatic. Thus both 6->3 and 6->2 admit arbitrarily long prescribed windows passing every local prime test. The d=1, n=3 instance is realized by the actual consecutive primes 315349,315361,315373,315377,315389,315407: its half-gaps are (6,6,2,6,9), and the apex 3 has payments (2,0,0,1).

These are explicitly unanchored controls for the fixed-prefix and sublinear-period arguments; they do not dispute an anchored first-failure exclusion.
