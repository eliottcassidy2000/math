# A common integral big-Witt carrier for the marked Roth evaluations

The [all-output packet](https://github.com/eliottcassidy2000/math/blob/7dfcdaac274c9af5047b39b76bdfa1356da7c232/research/absolute_shtuka_roth_all_output_packets_fit_original_terminal_caps_20261215.md) fits the released local terminal bounds at a selected prime. Its representatives were written separately at each prime. This note constructs a common **integral carrier of their values**, with an explicit coefficient height bound, and separates it from a common bounded-degree polynomial lattice for the witness rows. The construction uses the ordinary [big-Witt ghost and p-typical restriction](https://math.uchicago.edu/~drinfeld/Seminar-2019/Witt_vectors/Hesselholt%20on%20Witt%20vectors.pdf), not an added assumption about absolute Frobenius.

## A finite expression whose Euler coordinates give all primes

Fix actual integers x,y and an integral homogeneous binary form F of degree d. Add optional formal transverse parameters T,S for the two axes, and write
```
F(x(1+T),y(1+S)) = sum_(a,b) c_(a,b) T^a S^b.
E(U;T,S) = product_(a,b) (1−T^a S^b U)^(−c_(a,b)).
```
The product is finite, with a+b≤d and integer exponents, and belongs to 1+U Z[T,S][[U]]. Use its unique integral Euler coordinates A_m(T,S) given by
```
E(U;T,S) = product_(m≥1) (1−A_m(T,S) U^m)^−1.
```
Integrality and uniqueness follow just by solving one coefficient at a time, with no divisions. Taking the logarithmic derivative U E'/E gives, for every m,
```
sum_(a|m) a A_a(T,S)^(m/a) = F(x(1+T^m),y(1+S^m)).
```
At m=p^i every divisor is p^j. The left side is therefore the ordinary ith p-typical ghost polynomial in the coordinates A_(p^j). The right side is the ith ghost of F((1+[T])x,(1+[S])y) in W_p(Z[T,S]): integers have constant ghosts, and a Teichmüller parameter has ghost T^(p^i) or S^(p^i). Ghost injectivity over the torsion-free base proves equality of coordinates there. Reducing modulo p gives the actual Witt graph output at every p and every depth. The released [integer evaluation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L84-L92) uses the integer cast into Witt vectors, exactly the scalar operation checked by this ghost comparison.

In particular the powered output digit at level i of a length-n packet is obtained by reducing A_(p^i) and raising to p^(n−1−i); this permutes no named read and dilates the parameter exponents by that same p-power. The first carry is also on this carrier: at i=1 subtract the two named derivative terms from A_p mod p. The input tail values needed in those terms arise from the identical Euler construction on x(1+T) and y(1+S). Ratios with the terminal unit P₀ read these values as in the [original-cap packet](https://github.com/eliottcassidy2000/math/blob/7dfcdaac274c9af5047b39b76bdfa1356da7c232/research/absolute_shtuka_roth_all_output_packets_fit_original_terminal_caps_20261215.md). Nothing here identifies the actual bounded auxiliary multipliers at different primes.

## A uniform coefficient-height bound

Set M=max(1,sum |c_(a,b)|), and write ||P||_1 for the coefficient sum of absolute values. Each ghost polynomial has norm at most M. Taking total parameter degree in the ghost recursion gives deg_(T,S) A_m≤dm. For the height use induction, k=m/a, and submultiplicativity:
```
||A_m||_1 / (2M)^m
  ≤ M/[m(2M)^m] + sum_(k|m,k≥2) 2^(−k)/k < 1/2     (m≥2).
```
Here the first term is at most 1/8 and the sum is bounded by log 2−1/2. The base m=1 holds since A_1 has norm at most M. At powered length n this gives a coefficient height bound ≤(2M)^(p^(n−1)) and total parameter degree ≤d p^(n−1), independent of which digit i was chosen. This is a bound on the common **evaluation carrier**, not on a cross-prime lift of P₀B or a comparison of local norm spaces.

## Why bounded-degree ordinary scalar polynomials are a different demand

If x,y vary, these Euler coefficients are naturally **integer-valued** polynomials in the inputs: expand the finite product with binomial coefficients in c_(a,b)(x,y), then reconstruct the Euler coordinates recursively. Their input degree is at most dm at level m. There is no similar universal assertion of integer *coefficients*: for the scalar family with ghosts all x the first p-typical tail is (x−x^p)/p, not in Z[x].

In fact for the scalar family, representing the ith digit modulo p on **every integer x** by an integer-valued polynomial requires degree at least p^i, and this is attained by A_(p^i) for F=x. For degree <p^i, expand in the Newton basis binom(x,j) with integer coefficients. Mod p each coefficient with j<p^i depends only on x mod p^i, for example by (1+U)^(p^i)=1+U^(p^i) mod p; the argument works with negative x by formal series. But in W_(i+1)(F_p)=Z/p^(i+1) changing x by p^i leaves the lower digits fixed and changes digit i by one. For the graph output at T=S=0 the same lower bound holds in x whenever some marked integer (x,y) has F_X(x,y) a unit mod p: changing x by p^i changes F(x,y) by p^i F_X(x,y) mod p^(i+1) for i≥1. Thus the common integral series does not collapse the growing coordinate complexity into a fixed small polynomial bank.

The [Collatz fine-label comparison](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/abc-witt-point-versus-collatz-common-fine-label.md) motivated retaining a common named value rather than gluing its finite charts ad hoc. [Coefficient descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/coefficient-descent-vs-witt-truncation/README.md) supplies the crucial negative distinction: having scalar representatives for every prime does not identify a common admissible space. The [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) still asks for a global arithmetic comparison with a marked lattice and height. The Euler carrier links the values, not those remaining structures.
