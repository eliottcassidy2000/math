# Both reducible axes of the Armstrong carry chart

In the [value-ordered prime carry chart](https://github.com/eliottcassidy2000/math/blob/d2326984fdc560650108b8493db43d8254f682a2/research/narcissistic-value-ordered-two-digit-sieve.md), the value is n=a²+(at+1)² and its radix is b=a(1+t²)+t. The chart is used here as an **integer incidence** model, before testing primality. The [one-sided Pell veto](https://github.com/eliottcassidy2000/math/blob/cdf1ca79bcac902657626e1721662ed69e4df606/research/armstrong-two-digit-carry-pell-one-sided-fibers.md) classified reducible rows at fixed t, including the twin case. Counting *both* axes for a fixed downward shift m≥2 gives two distinct singular layers.

## The exact reducibility and candidate count

Define
```
T_m = {t≥1 : m(t²+1)−1 is a square},
A_m = {a≥1 : m−a² is a nonnegative square}.
```
The polynomial n−m in a at fixed t is reducible over Q iff t∈T_m (discriminant 4[m(t²+1)−1]); in t at fixed a it is reducible iff a∈A_m, where the factors are (at+1±sqrt(m−a²)). The positive shift n+m is irreducible over Q on both axes by its negative discriminants. This is reducibility over Q only: it does not decide fixed prime divisors of irreducible fibers.

Let R=sqrt(X). The number of marked incidences (a,t) with n≤X lying on at least one reducible fiber for n−m is
```
R (U_m+V_m) + O_m(log(2X)),
U_m = Σ_(t∈T_m) 1/sqrt(1+t²),
V_m = Σ_(a∈A_m) 1/a.
```
If m is square, T_m is finite because the associated difference of squares is m−1. For nonsquare m the solutions of z²−mt²=m−1 are contained in finitely many orbits of a fixed totally positive norm-one Pell unit U>1. In fact multiplying z+t√m by powers of U preserves both integer coordinates and the norm; reduce this positive real embedding to [1,U) and its conjugate (m−1)/(z+t√m) is bounded as well. Only finitely many integer pairs occur in that strip. Each orbit has geometric positive tail, giving O_m(log X) relevant t and Σ_(t>R)1/t=O_m(1/R) over the tail.

For fixed t the admissible a have positive cutoff (sqrt((1+t²)X−1)−t)/(1+t²), yielding R/sqrt(1+t²)+O(1) uniformly for relevant t. For fixed a the count is R/a+O_m(1). Intersections between these families number at most |A_m| times the number of relevant t, so their subtraction is included in the error. For n−m to be prime on a reducible fixed-a fiber, one integral linear factor must be 1 or −1; this allows finitely many t. On a reducible row, the two root magnitudes are O_m(1/t) and nonzero. For sufficiently large t, Gauss’s lemma gives integer linear factors with positive slopes and nonzero integer intercepts; slope at least 3 follows by making each root magnitude less than 1/2. Then each factor is greater than 1 at all positive a (each negative intercept has magnitude less than half the slope). At the finitely many remaining t the factors eventually both exceed 1. Thus the union is an actual eventual compositeness veto for n−m, with only finitely many prime exceptions for each m, although the incidence count itself does not test whether n is prime.

## The two layers and a Gaussian separation

For fixed t, log(b)/log(X)→1/2 at every positive normalized radius sqrt(n/X); at fixed a it tends to 1. Counting cutoffs at X times the square of a radius shows that each layer is uniform in the normalized radius. The summable Pell tail and negligible intersections therefore give the finite limiting measure, after division by R:
```
uniform_[0,1](d radius) × [ U_m δ_(1/2) + V_m δ_1 ](d radix exponent).
```
These deterministic thin families miss every compact bulk interval strictly between the two exponents.

The two axes can separate arithmetically. If T_m is nonempty, m divides a number of the form z²+1, so 4 cannot divide m and no odd prime factor of m can be 3 mod 4. A_m need not obey either restriction: m=4 gives a=2, m=18 gives a=3, and neither has a Pell row. This is stronger than merely asking whether both look like sums of two squares.

For m=2 the fixed-leading-digit line a=1 adds **an entire √X layer** to the previously isolated Pell weight U_2≈0.5475019194. Up to X=10^6 there are exactly 998 incidences on the a=1 line and 544 on the Pell rows, with overlap 4, for 1,538 in the union. Pell heights 2,12,70,408 are the four overlapping t; the cutoff at a=1 is 998. The count is independent of any prime asymptotic and does not transfer to the Hardy–Littlewood signed triangle on the complementary chart.
