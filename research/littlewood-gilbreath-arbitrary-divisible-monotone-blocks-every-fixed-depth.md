# Every fixed Gilbreath depth has arbitrarily long rising and falling divisible blocks

For any fixed depth d≥0, length L≥2, and modulus D≥1, there are infinitely many true consecutive-prime windows on which the half-gap difference array has the following properties:

* At every depth 0 through d, the visible row is **strictly increasing and positive**, with at least L cells of it in the window.
* Every displayed value is a **multiple of D**.
* There are infinitely many such windows with **strictly decreasing and positive** rows instead.

The prime span of each family is bounded in terms of d,L,D, independently of how late it appears. In particular *every* fixed row has infinitely many strict drops, strengthening the [two-row alternative](./gilbreath-genuine-folds-cannot-stay-in-bounded-boundary-strips.md). The divisibility statement also rules out a blanket finite bound on lengths of divisible positive runs in a fixed row, even for odd primes and even away from zeros. It does not rule out anchored, growing-scale, or density estimates.

## Prime patterns

Use Theorem 1 of [Banks, Freiberg and Turnage-Butterbaugh, Consecutive primes in tuples](https://arxiv.org/pdf/1311.7003). The theorem selects a fixed subset of m forms in a sufficiently large admissible common-slope family that takes consecutive prime values infinitely often. This uses the same approach as their increasing and decreasing gap corollary, but we choose larger geometric base and add a congruence to protect multiple iterated rows.

Set m=d+L+1, take k≥k_m from the theorem, and put g=2D. Choose B≥d+4 divisible by every prime ≤k. Use the k forms `g x+1+g B^j`, 1≤j≤k. For a prime dividing g all forms are 1. For p≤k not dividing g, offsets coincide modulo p, so at most one x-residue is forbidden. For p>k at most k residues are forbidden. Thus the family is admissible, and its intercepts are coprime to g. For the decreasing version replace + by − before gB^j; if desired translate the common x by a fixed integer to make all intercepts positive. Every prime in the selected block is 1 modulo 2D, so all half-gaps and all their absolute differences are divisible by D. The span is at most g(B^k−B).

In the increasing case consecutive selected exponents a<b<c give the half-gap ratio `(B^c−B^b)/(B^b−B^a)>B−1`, regardless of how many exponents were skipped. If a positive row has consecutive ratios ≥R>2, let y_i=x_(i+1)−x_i. Then
```
y_(i+1) ≥ (R−1)x_(i+1) > (R−1)y_i .
```
One difference loses at most one unit of adjacent ratio. Starting above B−1 and iterating d times leaves ratios above 1 throughout, and positivity is preserved. Reversing a finite word commutes with absolute differencing, so the reflected forms give the decreasing family. Being fixed translated patterns, these are exact repetitions on unboundedly late windows.

The conclusion concerns translated blocks at fixed depth, not the deep triangular boundary at the prime 2. In particular it does not replace the [one-step complete-shield propagation rule](./littlewood-gilbreath-uniform-complete-shield-propagation.md) or solve the problem of renewal there.
