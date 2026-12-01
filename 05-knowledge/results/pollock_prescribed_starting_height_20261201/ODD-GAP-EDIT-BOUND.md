# Odd-gap starting heights require edits growing as a power

This extends the [fixed-edit gap-1 bound](README.md). Write \(F(x)=(x^3-x)/6\), with five indices \(\ge2\) on each side, equal sums and square sums of indices, and gap \(h\) between the two sums of \(F\). Matching can be arbitrary; repeated indices and shared terms are allowed.

**Theorem.** For every fixed odd \(h\ge1\) and \(\epsilon>0\), the number of starting heights \(H\le X\) having a matched trade with all edits at most \(D\) in magnitude is
\[
O_{h,\epsilon}\bigl(D^4 X^{2/3+\epsilon}\bigr).
\]
In particular, for every \(0<\delta<1/12\), at most \(O_{h,\delta}(X^{1-2\delta})\) starts up to \(X\) admit edits bounded by \(X^{1/12-\delta}\). This is density zero even in each fixed residue class. Among possible trades at all heights outside the exceptional set, the minimum edit must exceed that threshold. The theorem does not assert such trades exist.

### Uniform count per edit vector

Put \(e_i=y_i-x_i\) and \(z_i=2x_i+e_i\) on the \(k\) active sites. The constraints are
\[
\sum e_i=0,\quad \sum e_i z_i=0,\quad
\sum e_i z_i^2=8h-\tfrac13\sum e_i^3,\quad z_i\equiv e_i\bmod2 .
\]
Let \(B=\max(2,(X+h)^{1/3})\); positivity bounds all actual coordinates and edits by \(O(B)\). Two or fewer active sites give no gap. Three are ruled out for odd gap by the [root cross-difference parity argument](README.md#3-why-a-fixed-edit-bank-cannot-be-an-absolute-gap-1-inverse).

Subtract an active midpoint from all coordinates, then eliminate another coordinate using the linear constraint. If the eliminated weight is \(e_j\), the surviving quadratic form before clearing denominators is \(\operatorname{diag}(e_i)+ee^\mathsf{T}/e_j\). Its determinant is the product of its diagonal weights times minus the anchor weight over \(e_j\), hence nonzero. In the \(k=5\) case, choose both surviving binary coordinates and the eliminated one to have nonzero combined weight; some triple has this property, since vanishing of every triple sum would force all weights equal and zero. The binary principal block is nonsingular by the same determinant calculation. Slice by the third surviving coordinate. Completion of the square in this block leaves a scalar quadratic in the slice coordinate with nonzero leading coefficient (the Schur complement of the nonsingular ternary form). At most two slices have zero scalar, where the solutions lie on at most two lines, or are a point. Those slices cost \(O(B)\) points total. Each of the other \(O(B)\) slices costs \(O_\epsilon(B^\epsilon)\) points by the uniform norm bound below. Translation back adds a factor \(O(B)\).

For \(k=4\) the quotient is binary. A nonzero scalar costs \(O_\epsilon(B^\epsilon)\) points; a zero scalar costs at most one point if nonsplit, and the next section rules out an actual solution in the split case. Translation and the shared inactive index each cost \(O(B)\). The number of vectors with \(|e_i|\le D\) is at most \((2\lfloor D\rfloor+1)^4\), as the fifth entry is determined by the first four. This proves the theorem after adjusting \(\epsilon\).

**Uniform binary bound.** For \(Au^2+Cuv+Ev^2+Fu+Gv+J=0\), assume \(A\ne0\), using a swap or one of the shears with coefficients \(0,\pm1\) if necessary. Define \(\Delta=C^2-4AE\ne0\), \(K=2CF-4AG\), \(M=F^2-4AJ\); the injective map \((u,v)\mapsto(2\Delta v+K,2(2Au+Cv+F))\) gives
\[
x^2-\Delta y^2=K^2-4\Delta M .
\]
All coefficients, coordinates and their images have size at most a fixed power of \(B\), independent of the edit vector. For nonzero right side \(n\) and square \(\Delta\), use factorization. Otherwise \(x+y\sqrt{\Delta}\) is an algebraic integer in the quadratic field and generates an ideal dividing \((n)\). There are at most \(\tau(|n|)^2\) such ideals, uniformly in the field: for a rational prime power \(p^a\) in \(|n|\), even the ramified count \(2a+1\) is at most \((a+1)^2\). In an imaginary field there are at most six units. For a real unit with absolute value \(t>1\) in one embedding, the integer trace, after sign normalization, is \(t+t^{-1}\) or \(t-t^{-1}\); hence \(t\ge(1+\sqrt5)/2\). Both embeddings of a norm solution are polynomially bounded, and nonzero norm bounds each from below by the inverse of a polynomial bound. Generators of any one ideal are unit multiples, so at most \(O(\log B)\) lie in the allowed window. The divisor bound and this logarithm give \(O_\epsilon(B^\epsilon)\) uniformly.

### The split zero-scalar case cannot have odd gap

Split requires a positive rational square product of the four weights, by the determinant calculation. Thus use weights \((a,b,-c,-d)\) with \(a+b=c+d=s\), all four positive in this notation. The zero scalar condition is \(h=s(cd-ab)/8\). Equality of the weighted means and weighted square sums gives the additional identity
\[
ab(z_1-z_2)^2=cd(z_3-z_4)^2 .
\]
If \(s\) is odd, both pairs of weights are mixed-parity, and both midpoint differences are odd. Their products therefore have equal positive 2-adic valuation and, after removing its power of two, agree modulo 8. So \(16\mid(cd-ab)\) and \(h\) cannot be odd.

If \(s\) is even and all weights are odd, \(abcd\) being a square implies \(ab\equiv cd\bmod 8\), and the even \(s\) supplies another factor of 2. If all weights are even, \(\sum e_i^3\) is divisible by 16: after removing a factor 8 the remaining cube sum is even, since the weights still sum to zero. That also rules out odd \(h\) by \(\sum e_i^3=24h\).

The only case left has one odd pair and one even pair. Put the odd pair first (negating the roles of the two pairs if necessary, which only changes the gap's sign). Since \(cd-ab\) is odd, odd \(h\) implies \(v_2(s)=3\). Thus \(ab\equiv -1\bmod8\). If \(c,d\) have a 2-adic valuation below 3, they must both have the same valuation \(j\in\{1,2\}\).
* For \(j=1\), their odd parts sum to 4 modulo 8, so their product is 3 modulo 8. Multiplying by \(ab\) gives 5 modulo 8, not a square.
* For \(j=2\), their odd parts sum to 2 modulo 4, with product 1 modulo 4. Multiplying by \(ab\) gives 3 modulo 4, not a square.

Therefore both \(c,d\) are multiples of 8. The linear constraint implies \(z_1\equiv z_2\bmod8\). They are both odd, so the left weighted square sum is \(sz_2^2\equiv8\bmod16\). On the right, \(c,d\) are multiples of 8 and \(z_3,z_4\) are even, giving zero modulo 16. This last contradiction finishes the proof.

**Implication for inverse search.** For gaps such as \(1,7,23,49\), searching a fixed bank of edits misses almost all starting heights asymptotically, even with all initial shapes available. Even a bank that expands to edits of size \(X^{1/12-\delta}\) is generically too small. The conclusion concerns the marked equal-moment problem, not ordinary Pollock.

As a finite illustration, [odd-split-replay.js](odd-split-replay.js) finds four odd candidates with square product and zero scalar for weights of size at most 70. All fail midpoint parity. The smallest rational candidate is gap 525; the replay also finds 137 even-gap controls that pass.
