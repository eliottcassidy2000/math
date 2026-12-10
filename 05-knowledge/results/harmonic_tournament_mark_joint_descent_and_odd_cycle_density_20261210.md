# Tournament descent has a joint obstruction and a square-root density

[Shannon's tournament mark](https://github.com/eliottcassidy2000/math/commit/f4f24509104a7cf6aafb0ba1417882fa43281cd5) detects an even Frobenius cycle even when permutation sign forgets it. Two further readouts quantify the difference: an exact test for *simultaneous* descent, and an asymptotic count on any fixed projected line with finitely many forbidden closed points.

## Joint descent

Let G act by permutations on a finite marked set. A tournament invariant under every G comparison exists exactly when the image of G has odd order. Indeed an element interchanging a pair would reverse its arc. If the image has even order, Cauchy's theorem supplies a nontrivial involution, hence such a pair. Conversely an odd-order stabilizer of an unordered pair cannot interchange it, so orient one representative in each unordered-pair orbit and transport: the result is consistent. The exact number is 2^b, where b is the number of those orbits.

For one Frobenius permutation with cycles of odd lengths d_1,...,d_m, this gives
```
b = sum_i (d_i-1)/2 + sum_(i<j) gcd(d_i,d_j).
```
Inside a cycle, the unordered pairs are indexed by cyclic distances up to reversal. Between cycles the number of orbits of the simultaneous rotation is gcd of their lengths. Checking generators separately is not sufficient: two 3-cycles (123) and (124) each admit a tournament, but generate A4, whose involutions prevent a common one. This is an obstruction from composing labeled comparisons, not from the parity of any individual input.

## What fraction of stable sets carry a tournament?

Fix one descended projective line over F_q and delete finitely many closed points, such as the forbidden duad cycles of a fixed twist. Let N_d count remaining closed points of degree d. A Frobenius-stable set of distinct marks is a union of complete closed points. Hence the ordinary set generating function is G(t)=product_d (1+t^d)^(N_d), while the number of sets that admit a descending tournament is the coefficient of
```
G_odd(t)=product_(d odd) (1+t^d)^(N_d).
```
This counts sets admitting the structure, not all chosen orientations, and it is for a fixed descent frame; it does not treat multiple descents of the same underlying orbit as extra sets.

There is a positive explicit square-root law. Write n_d for the number of forbidden points of degree d on the whole line, and set
```
B=(1-q^(-2)) product_d (1+q^(-d))^(-n_d),
C=exp( sum_(d odd) [ N_d log(1+q^(-d)) - 1/d ] ).
```
Then the ordinary coefficient is asymptotic to B q^r, and the tournament-admissible coefficient to
```
sqrt(2) C q^r / sqrt(pi r).
```
In particular even orientation has limiting fraction one half (the signed series has only roots of unity as poles, as in [Euler's parity probe](https://app.slack.com/archives/C0CR5PHT4LR/p1796880269247399)), whereas tournament descent has fraction asymptotic to sqrt(2)C/(B sqrt(pi r)), tending to zero. This remains true with any fixed finite exclusions.

For the ordinary count use the projective-line squarefree product
```
G(t)=(1+t)(1-q t²)/(1-qt) * product_d (1+t^d)^(-n_d).
```
For the second, the closed-point formula gives N_d=q^d/d+O(q^(d/2)) on the line apart from the finite exclusions. For x=qt,
```
G_odd(x/q) = H(x) * sqrt((1+x)/(1-x)),
log H(x)=sum_(d odd) [N_d log(1+(x/q)^d) - x^d/d].
```
The error terms converge analytically on a disk of radius greater than one, and H(1)=C. At x=1 the leading coefficient is therefore sqrt(2)C times that of (1-x)^(-1/2); the singularity at x=-1 starts at exponent +1/2 and contributes only order r^(-3/2). This proves the displayed law and shows how the forbidden cycles change its constant without changing the exponent.

[Euler's strong-flow criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796880357802809) changes the exact finite count but not the leading law. For odd r an admissible nonempty set has an odd number of cycles, so it always admits a strong orientation (the singleton is trivially strong). For even r the only failure within the odd-cycle sector is two coprime odd cycles. Their count is at most a constant times q^r sum_(d=1..r-1) 1/(d(r-d)) = O(q^r log(r)/r), since N_d=O(q^d/d). This is lower order than q^r/sqrt(r), so strong tournament descent has the same leading constant. This compares existence, not the often very different number of strong and non-strong orientations.

The tournament thus reads a genuinely stronger descent invariant than orientation. The odd-group test also makes clear which missing information cannot be repaired by merely accumulating signs from independent views.
