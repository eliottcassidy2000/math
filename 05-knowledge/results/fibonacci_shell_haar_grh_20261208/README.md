# Fibonacci shell balances: guarantee orthogonality, not prime cancellation

This extends the [odd-square GRH reduction](https://github.com/eliottcassidy2000/math/blob/4e00206055994ea0d92a1f0ac4a89c27a5b418ab/05-knowledge/results/odd_square_windows_grh_reflection_20261208/README.md), [Fibonacci/Ferrers carry analysis](https://github.com/eliottcassidy2000/math/commit/a6698166f80c603a756d1a6ab382466d509391e3), [9–16–25 and the three ghost cycles](https://github.com/eliottcassidy2000/math/commit/a02008f4780ec1ef71e3a828669a729cfcf3757e) and [additive Catalan](https://github.com/eliottcassidy2000/math/commit/91d549bf833ed83d7b9920c415cf80c131511ca7).

## The guaranteed part: replace arbitrary covariance by a change of basis

For any signed (or complex) shell values \(e_j\), take a block of Fibonacci length \(F_m\). Split it recursively into successive children of lengths \(a=F_{m-1}, b=F_{m-2}\) until singletons (the final split is \(2=1+1\)). This is the positive Fibonacci recurrence underlying the [Zeckendorf decomposition](https://arxiv.org/abs/1207.4497): a prefix meets a chain of noncomplete blocks and takes at most one completed left sibling at each level. Use \(S_A,S_B\) for the child sums. Normalize the child constant vectors to length one; the parent mean and contrast are
\[
\begin{pmatrix}Y_I\\Z_I\end{pmatrix}
=\frac{1}{\sqrt{a+b}}
\begin{pmatrix}\sqrt a&\sqrt b\\\sqrt b&-\sqrt a\end{pmatrix}
\begin{pmatrix}S_A/\sqrt a\\S_B/\sqrt b\end{pmatrix}.
\]
That matrix is orthogonal. Contrasts at disjoint nodes have disjoint support; at nested nodes the lower contrast has mean zero where the upper contrast is constant. Thus **all contrast modes are orthogonal for every input**, not just primes. This is a deterministic weighted Haar decomposition on the tree. It is orthogonality of the probes in counting measure, not a probabilistic assertion that prime blocks have independent errors.

There is a stronger, sign-friendly identity with no radicals. Set
\[
D_I=\frac{bS_A-aS_B}{a+b}.
\]
For a cut t places into I, subtract the straight-line interpolation \(t S_I/(a+b)\). If \(t\le a\), the difference is the corresponding child deviation plus \((t/a)D_I\). If \(t=a+\ell\), it is the corresponding right-child deviation plus \((1-\ell/b)D_I\). So a prefix is the root interpolation plus a sum along **one** boundary chain, with every coefficient of \(D_I\) between 0 and 1. This is the guarantee that replaces the uncontrolled signed cross products of shell sums. It does not bound the values of \(D_I\).

## The actual GRH target in this chart

Let \(e_j\) be the centered prime character sum on the j-th odd-square shell. For each modulus and character, the following is equivalent to the fixed-modulus Dirichlet GRH estimate from the previous note: for every \(\epsilon>0\), the root sums and all \(D_I\) inside each Fibonacci prefix frame of size \(M\) are \(O_{q,\epsilon}(M^{1+\epsilon})\). Forward, the bound for every prefix gives bounds on any interval by subtraction and hence on each \(D_I\). Conversely the prefix identity has depth \(O(\log M)\); absorb the logarithm by taking a smaller epsilon. Consecutive Fibonacci frame sizes have bounded ratio, and the odd-square interpolation extends the original prime estimate. Orthogonality alone does not prove these uniform bounds, and cannot even constrain the root sum for an arbitrary constant error vector.

For the **one-sided** remainder of the established [Alpöge–Sernau proof route](https://www.pmf.unizg.hr/_news/82685/grh.pdf#page=10), apply the identity instead to increments of \(R\) on an annulus of odd-square indices of length comparable to \(J\). A sample inside is the convex interpolation of the two endpoint remainders plus attached contrasts. Thus endpoint upper bounds of \(O(J^{-1+\epsilon})\) and an upper budget \(O(J^{-1+\epsilon})\) for the sum of positive contrasts along every cut spine suffice. No lower bound on those contrasts is needed. A uniform upper bound per contrast suffices with a logarithmic loss. This preserves the one-sided nature of the problem and gives a positive certificate to target; the arithmetic budget itself remains to be proved by a new method. The known Dirichlet result has [independent Lean verification](https://math.mit.edu/~drew/shortgrh/).

## Why the older arithmetic pictures fit without collapsing into one another

- **The additive Catalan mark.** The ordered pairs \((5,3)\) and \((2,7)\) have totals 8 and 9. Retaining the marked matching gives displacement \((-3,4)\), length 5. The total changes by 1 while the left-minus-right contrast changes by \(-7\); \(2(3^2+4^2)=1^2+7^2\). This is literally the equal-block Haar rotation of a marked difference. Sorting before matching would instead give \((-1,2)\), so the Pythagorean displacement depends on the prescribed labels.
- **The 9–16–25 braid.** For block lengths 9 and 16 the orthogonal merge matrix is exactly \(5^{-1}\begin{pmatrix}3&4\\4&-3\end{pmatrix}\). The already verified stochastic Yang–Baxter relation uses spectral parameters \(9+16=25\) for a different purpose: exchanging ordered relay stages. One is orthogonal sum/contrast, the other weights straight/crossed transitions. The shared invariant is an exact additive size law, not operator identity. The archived Ferrers check shows the actual single carry \(16=13+3,\ 9=8+1\), hence \(25=21+3+1\); the rows 3 and 1 pass unchanged.
- **The six signed ghost displays.** The labels 16,9,25 land respectively on the three known \(3n-1\) positive odd-only cycles represented by 1,5,17. Negation conjugates these to \(3n+1\) on negative integers, so this is three cycles drawn in two signed charts, not six independent orbits and not a cycle classification. The exact \(6/\pi^2\) is instead the product of coprimality gates \(1-p^{-2}\); the archived result uses these gates to guarantee positive relative density of primitive Pythagorean parameters in each fixed finite 2-adic shadow box. It does not control unbounded itineraries or prime-shell phase. The analogy that survives is: primitive density and Haar orthogonality are guaranteed at their own level, while the remaining directed contrast must be measured.

Run `node replay.js` for the positive-prefix and Parseval identities through a 987-leaf Fibonacci tree, the marked additive displacement, and the six signed cycle checks.
