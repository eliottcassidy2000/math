# The exact cost test for contiguous worst erasures

The [monotone-curvature theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5ab920c0d2093db104234b040fb7c0367b68fcd8/sources/project-zeros-phase-erasure-sharp-power-two-and-monotone-curvature.md) proves that in a balanced circular phase bank contiguous losses are worst for powers p≥2, with a 10-of-16 counterexample below 2. The exact condition is discrete and weaker: for any convex sequence f on the positive integers the balanced bank has a contiguous worst erasure for **all** k≥m, all m, and all erasure budgets, if and only if
```
 f(3q+2)+2f(q+1) ≥ 2f(2q+2)+f(q)
 for every integer q≥1.
```
When this holds, the same balanced bank attains the original minimax lower bound. Moreover for powers x^p, **every p>1 works whenever k≥2m**: the subquadratic obstruction can only occur in the regime where the smallest nominal gap is one.

## Exact discrete criterion

Put q=floor(k/m), and x_a=ceil((a+1)k/m) for the largest length of a run consuming a erasures. In a balanced bank a contiguous run uses only gaps q and q+1. The largest total gives the largest penalty by nondecreasing discrete increments. Write G(a) for that penalty; an arbitrary collection of separated merged runs has penalty the sum of its constituent penalties. The ceiling identity from the cited comparison gives d=x_a+x_b−x_(a+b) in {q,q+1,q+2}, and
```
 G(a+b)−G(a)−G(b)
 = f(x_a+x_b−d)−f(x_a)−f(x_b)+(d−q)f(q+1)+(q+1−d)f(q).
```
For d=q or q+1 ordinary discrete convexity suffices by the equal-sum two-part majorization. For d=q+2 both x_a and x_b are at least 2q+2: this follows from x_a≥3q+1 for a≥2, and when a=1 with ceil(2(k/m−q))≤1 the ceiling overflow is at most one. The expression is nondecreasing in each of x_a,x_b by the discrete increment rule (the merged part is at least as large as each original part). Its lower bound at x_a=x_b=2q+2 is exactly the displayed test. This gives superadditivity without needing a continuous interpolation, and the general minimax lower bound is unchanged.

Conversely take k=10q+6 and m=10. The balanced gap word has the same small/large pattern as the original 10-of-16 example. With two erasures the largest contiguous block merges q,q+1,q+1; two separated losses can both merge q+1,q+1. Cancelling common unchanged parts leaves exactly (3q+2,q+1,q+1) versus (2q+2,2q+2,q). Thus every failed test gives an explicit balanced-bank counterexample with two erasures. In particular monotone discrete curvature is not necessary: f(n)=n²+ε(−1)^n, 0<ε<1/2, is strictly convex on the integers and has alternating second differences. Its q=1 test ties; for q≥2 the quadratic surplus is 2(q²−1) and the alternating perturbation contributes at worst −4ε.

## Why sparse phase banks tolerate subquadratic powers

Let h(t) be the difference of the sums of (x−t)_+ on the two displayed triples, in contiguous-minus-scattered order. It is nonpositive below q+2, nonnegative above q+2, and vanishes off [q,3q+2]. This can be checked at the hinge breakpoints, as in the original theorem. At f(x)=x log x the cost difference F(q) is precisely the integral of h(t)/t. Its derivative as a function of real q is
```
 F′(q) = log((3q+2)^3/(16q(q+1)^2)) > 0,
 F(2)  = log(1024/729) > 0.
```
For a power p>1 replace the weight 1/t by p(p−1)t^(p−2); its ratio to 1/t is strictly increasing. The one-change sign pattern of h says the new integral is at least p(p−1)(q+2)^(p−1) times the old one. Thus every q≥2 passes every power p>1. At q=1 the original counterexample still gives failure for every 1<p<2, so the threshold for uniform concentration **across all densities** is unchanged. All statements concern phase gap costs on a shared input, not the missing comparison across primes in the absolute-shtuka reconstruction. As with the [marked subset-valuation bank](https://github.com/eliottcassidy2000/abstract-structures/blob/60122467f8ab81c5bf0514157c01e9de1d52b0ac/abstract-concepts/split-prime-valuation-width-of-subset-rotation-banks.md), the family of allowed losses, not just its size, governs what is forced; the algebra and the costs are different.
