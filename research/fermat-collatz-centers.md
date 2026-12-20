# Agreement and disagreement between the two Collatz centers

**PROVED, conditional on compositeness.** Take \(k=2^n,\ P=2^k+1,\ n\ge5\). If \(P\) is composite there is a minimum multiplicative-degree invariant \(Y\) with odd marked pairing such that, for **every unit displacement** \(t\bmod P\),
\[
  \boxed{\left|\Pr\{Y(x)\ne Y(x+t)\}-\tfrac12\right|
                  \le \frac{8}{5\sqrt k}.}                       \tag{1}
\]
The probability is uniform over \(x\) for which **both** inputs are units. In particular the bound is below \(0.000018\) at \(n=33\). There is no random-orbit assumption. At a prime every rotation- and tripling-invariant function is constant. Establishing (1) for a constructed invariant on every unknown rung without assuming compositeness remains **OPEN**.

## The two centers

Write \(U=(\mathbb Z/P)^\times\), \(J=1+2^{k/2}\). We require \(Y(2r)=Y(3r)=Y(r)\) and \(Y(Jr)=1+Y(r)\) on \(U\). Extend by zero off the units. For an odd Collatz step with a specified power of two removed,
\[
 \frac{3z+1}{2}+1=\frac32(z+1),\qquad
 \frac{3z+1}{4}-1=\frac34(z-1).
\]
Thus \(Y(z+1)\) is conserved on the first branch and \(Y(z-1)\) on the second. Before taking a branch the two readings differ on the fraction in (1), using \(t=2\). This works for any other pair of centers with unit separation as well.

Both measurements can be realized on positive integers through an arbitrary prescribed length \(b\) at the same initial **residue** \(z\). Take \(B>2b\), and choose positive \(u,v\) solving \(2^B u=z+1,\ 2^B v=z-1\bmod P\). Begin with \(2^Bu-1\) and \(2^Bv+1\) respectively. After \(i\le b\) odd steps they are
\[
                   2^{B-i}3^iu-1,\qquad 2^{B-2i}3^iv+1 .
\]
At each step the indicated power of two removed is exact because the new value is odd. This construction uses two lifts, with no assertion that one integer follows two different branches.

## The character and the exact average over its shifts

Use the [least-degree theorem](fermat-multiplicative-degree.md). Write
\[
  h=\min_{p\mid P} v_2(p-1),\quad m=2^{h-n-2},\quad
  A:U\longrightarrow\mathbb Z/(2m),\quad
  A(2)=A(3)=0,\quad A(J)=m
\]
for a surjective additive phase on the multiplicative group. It factors through the radical since reduction has odd-order kernel. Let \(S\) be the set of primes where the local component of \(A\) is nontrivial. It is nonempty. Let \(y\) be any binary word of length \(2m\) with \(y_{i+m}=1+y_i\), and let \(Y_c(x)=y_{A(x)+c}\). Each has minimum multiplicative difference degree \(m\) and toggles on every pair, hence has odd marked pairing.

Define the signed correlation \(R_c(t)=\mathbb E_x(-1)^{Y_c(x)+Y_c(x+t)}\). Then
\[
 \frac1{2m}\sum_{c=0}^{2m-1} R_c(t)
                           =\prod_{p\in S}\frac{-1}{p-2}.       \tag{2}
\]
In particular for \(m=1\) this is the exact value of **every** \(R_c(t)\), since the shifts are complements.

To prove (2), expand \(f(j)=(-1)^{y_j}=\sum_a b_a\exp(2\pi i aj/(2m))\) with normalized Fourier coefficients. Only odd \(a\) occur by the toggle. By orthogonality \(\sum |b_a|^2=1\). Averaging over \(c\) keeps only frequency pairs \(a,-a\). The resulting character is evaluated at a ratio of the two arguments. Modulo each \(p\in S\), \(x\mapsto (x+t)/x\) maps the admissible residues bijectively to the nonzero residues other than 1. Every odd power of the local character is nonprincipal. The sum on this set is therefore \(-1\). The Chinese remainder theorem gives independence of these averages, also for repeated prime factors, proving (2).

## Why one fixed word works for all displacements

For a single pair of odd frequencies the local sum is a constant of absolute value one times
\(\sum_{z\bmod p}\chi(z)\psi(1-z)\) after rescaling, with both characters nonprincipal and extended by zero at zero. Its magnitude is at most \(\sqrt p\). Indeed if the characters are inverses, substitution \(z/(1-z)\) gives magnitude one. Otherwise multiply their two Gauss sums for the same nontrivial additive character and group terms by the sum of the two inputs. The zero group vanishes, and the product equals the displayed sum times the Gauss sum for \(\chi\psi\). Each nonprincipal Gauss sum has squared magnitude \(p\), by grouping the square by ratios and summing the additive character first. Thus
\[
                 |R_c(t)|\le
        \left(\sum_a|b_a|\right)^2\prod_{p\in S}\frac{\sqrt p}{p-2}.
\]
For an arbitrary toggle the coefficient factor is at most \(m\) by Cauchy–Schwarz. Choose now \(y_j=[j\ge m]\) on least representatives, the high Nim bit. For odd \(a\),
\[
            |b_a|=\frac{1}{m|\sin(\pi a/(2m))|}.
\]
For \(m\ge2\), pair \(a,2m-a\) and use the chord bound on \([0,\pi/2]\). The sum is at most \(2\sum_{1\le a<m,\ a\ {\rm odd}}1/a\le2+\log m\), using the integral of \(1/(2x+1)\). This bound holds also for \(m=1\).

Each \(p\in S\) is at least \(4km+1\), so every local factor is less than one. Retaining just one gives a bound \(16/(15\cdot2\sqrt{km})\) on their product since \(p\ge33\). Finally \((2+\log m)^2/\sqrt m\le16/\exp(1)<6\) by differentiation. Dividing the correlation bound by two gives (1) for every shift of this one word.

## The two thirteens at both widths

The [cycle labels](fermat-two-thirteens.md) show that for \(F_5,F_6\) the sign is the quadratic character modulo \(q=6700417,274177\) respectively. The exact disagreement fraction in both cases is \((q-1)/(2(q-2))\), by (2). The sign alone takes three of the six unit cycles at the first size and seven of the fourteen at the second. In either case it takes one of the two odd cycles.

There is a direct link to the [Nim counter](fermat-nim-counter.md). Restrict the starts in that counter to units and write \(Y^U_l\) for its output. This simply replaces the values at nonunits by zero. At \(F_5,F_6\) the two original phase counts are \(12,17\) and \(33,28\), so \(Y^U_1\) is exactly the nonsquare and square indicator, respectively, on units. Its **spatial** degree is exactly 29 and 61 by the [first](fermat-marked-subtrace.md) and [second](fermat-six-degree.md) coefficient classifications. It misses the only possible degree-\((k-2)\) row, which uses exclusively nonunit cycles, and pairs oddly.

Even this choice of extension matters. With all starts allowed, on nonzero multiples of \(p=P/q\) the first counter has the same sign read, since \(3\) is a square modulo \(q\), and zero modulo \(p\) forces the start to be zero there. Thus the full \(Y_1\) takes half of the corresponding nonunit cycles, an odd number at both widths. Its degree rises by one to 30 and 62 without changing a single marked value. More generally every successful \(Y^U_l\) has spatial degree at most \(k-3\), because unit cycles have even length at a composite and the [two-omission coefficient](fermat-carry-fourier-degree.md#exact-degree-of-the-mark-itself) counts their total class parity.

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_collatz_centers.py`. The [checker](../04-computation/experiments/fermat_collatz_centers.py) exhausts both quadratic sign rows for displacement one, tests the local averaging identity at phase lengths 4, 8 and 16 over primes 17, 41 and 97 for every nonzero displacement, and tests 128 positive starts of length twelve per index at \(F_5\) through \(F_8\). The three local tests exercise the character calculation independently of the Fermat conditions.
