# At 3, the Hall ordered-root and discriminant covers see more than the norm conic

The [ordered-root isogeny calculation](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md) uses the genus-one quartics
```
C: w² = -3r⁴-3r²-1,
D: s² = -27k⁴+9k²-1.
```
The arithmetic boundary at which the finite-field cubic residue read degenerates has an exact local classification.

**Theorem.** Over Q, the smooth projective models of C and D have local points at every place except the real place and 3. If K/Q_3 is any finite extension with ramification index e and residue degree f, the following is the exact common condition for C(K) and D(K) to be nonempty:
```
f is even, or 4 divides e, or -3 is a square in K.
```
When the condition holds there are also points away from the finitely many degenerate parameter fibers. In particular Q_3(sqrt(-3)) and the unramified quadratic extension work, but Q_3(sqrt(3)) does not. The result concerns this finite Hall family's arithmetic covers, not a claim about a general Hall matrix or Erdős #600.

## At the ordinary places

The quartics are everywhere negative over R, including the leading coefficients at infinity. At 2 explicit finite points follow from r=1 on C and k=1/2 on D: the right sides are -7 and -7/16, respectively, and -7 is a 2-adic square. These points are nonbranch points so they can be perturbed away from exceptional parameters. For p>3, each reduced quartic is separable by differentiation, with invertible leading coefficient, so its smooth projective reduction is a genus-one curve over F_p. Hasse's bound guarantees a point there and smooth Hensel lifting gives a local point. The lifted smooth curve has a full local open neighborhood.

## All extensions of Q_3

Normalize valuation by v(pi)=1, so v(3)=e. If f is even, -1 is a square in the residue field and consequently in K, giving finite points at r=0 or k=0. If -3 is a square, both curves have a point at infinity, and one can equally take sufficiently large finite r or k, where their leading terms are that square class.

Now assume f is odd and -3 is not a square. For integral r or k, the right side is -1 modulo the residue field and is nonsquare. For nonintegral coordinates use u=1/r or u=1/k, dividing the equation by the fourth power of its original coordinate. This gives respectively
```
C: W² = -3 - 3u² - u⁴,
D: S² = -27 + 9u² - u⁴.
```
Here v(u)>0. In C the middle term cannot be of minimum valuation. In D, if 4v(u)<=3e, then 2e+2v(u)>4v(u); if 4v(u)>=3e, then 2e+2v(u)>3e. In both curves the only possible minimum tie is between the constant and last term; away from the tie the square class is either -1 or -3, neither square. Infinity fails by the same constant test. A tie requires 4v(u)=e or 4v(u)=3e, respectively, which is possible exactly when 4|e.

Conversely, when 4|e and -3 is nonsquare, the residue of 3/pi^e is a square because -1 is nonsquare and e is even. The same is true for 27/pi^(3e). In a residue field of order 3^f with odd f, fourth powers are exactly the squares. Choose the unit of u so that its fourth power in the residue field equals this normalized positive constant (using v(u)=e/4 or 3e/4). Then after dividing the right side by the relevant even power of pi, its residue is -2 times that square, hence a nonzero square in characteristic 3. It lifts to a square in K. This proves both sufficiency and necessity.

## A shared conic that cannot recover the lift

Both quartics map to U²+3V²=-1:
```
C: (U,V)=(2w, 2r²+1);
D: (U,V)=(2s, 6k²-1).
```
The conic has the explicit point (1,sqrt(-6)/3) over Q(sqrt(-6)). But at 3 this number field completes to Q_3(sqrt(3)), because -2 is a square in Q_3. The local criterion excludes both quartics there. So even solving the shared conic over the *same number field* does not recover either marked square on it. This is a direct local-global distinction between the underlying norm relation and the actual ordered-root/discriminant coordinates, not just a point-count analogy.
