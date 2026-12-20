# Consecutive integer labels suffice for the anchored minor

**PROVED with the [effective character tail](fermat-prime-tail.md).**
Let \(P=F_n=2^{2^n}+1,\ n\ge33,\ X=P^{0.1317}\).
Suppose \(P\) is squarefree and every prime dividing it exceeds
\(X\). Write \(D\) for the binary [minor anchored at 3](fermat-height-labels.md).
Then
\[
 \boxed{\ P\text{ composite}\quad\Longleftrightarrow\quad
 \exists j\ge1:\quad j+1<P^{0.2634},\quad
 P^+(j(j+1))\le X,\quad D(j,j+1)=1 .\ }                       \tag{1}
\]
Here \(P^+\) is the largest prime factor. Thus both labels are
units. For a prime the sign quotient is zero.

In particular we can take a **positive integer** \(u<P^{0.2634}/2\)
and one of the two near doublings
\[
                         D(u,2u\pm1)=1 .
\]
Halve the even label in (1), using invariance under doubling and
symmetry of \(D\). For an actual odd Collatz step one may lift the
residue \(j/3\bmod P\), as in the
[rational neighbor theorem](fermat-adjacent-minor.md). This does
not give the same bound on the positive odd Collatz start.

As in the rational result, an excluded case at a composite
already gives a [direct relation for the original one-round matrix](fermat-height-pairing.md#a-deterministic-small-label-alternative).
If \(P\) has a repeated prime factor, a nonzero start squares
to zero, giving a period. If \(P\) has a prime divisor up to
\(X\), sum over multiples of that divisor. Otherwise a hit in
(1) gives a nonconstant null vector by the height projection.
Finding an exit without assuming compositeness is **OPEN**.

## Finitely many tests giving the exact obstruction

Use a symmetric binary bilinear form \(B\) on valuation parities at
the primes up to \(X\), with 2 and 3 in the radical. For every
prime \(5\le q\le X\) and \(1\le a<q\), find the integer
\(1\le b<q\) with \(ab\equiv-1\bmod q\). Test
\[
        (ab,ab+1),\qquad ((q-a)b-1,(q-a)b).                    \tag{2}
\]
Omit a pair starting at zero. Both entries in each pair are below
\(q^2\). Each multiple of \(q\) has cofactor below \(q\), and its
other neighbor is already factored into two smaller integers.
Consequently these are all legitimate choices in (1).

The exact space of forms vanishing on (2) is the direct sum of

* the individual diagonal forms \(v_l(x)v_l(y)\) for primes
  \(5\le l\le X\), and
* the local forms \(\tau_p\) at primes \(p\equiv1\bmod24,\ p\le X\)
  from the [rational classification](fermat-adjacent-minor.md#why-the-rational-constraint-is-substantial).

The extra diagonal terms really are invisible. Consecutive integers
are coprime. For example \(v_5(x)v_5(y)\) vanishes on every integer
neighbor pair but is one at \(x=1/5,\ y=6/5\).
Each \(\tau_p(x,y)=v_p(x)\eta_p(y_0)+v_p(y)\eta_p(x_0)\)
also vanishes on these pairs, where \(x_0,y_0\) are the parts
prime to \(p\) and \(\eta_p\) is the nonsquare bit.

**Proof of exhaustion.** Remove the diagonal and proceed through
the primes in increasing order, subtracting previously determined
local forms. At \(q\) the remaining form vanishes on all pairs of
integers smaller than \(q\). Define \(f(a)=B(q,a)\) for \(a<q\)
using this remaining form. Since \(ab+1=qc\) with \(0<c<q\),
\[
           0=B(ab,qc)=f(a)+f(b).
\]
The second pair yields \(f(q-a)=f(b)\) in the same way.
If \((q-a)b=1\), both \(q-a\) and \(b\) equal one, so the
identity is automatic. Therefore \(f(a)=f(q-a)\).
The small-product rule holds by bilinearity.

For completeness, multiplication now descends to the group modulo
\(q\). To prove \(f(ta)=f(t)+f(a)\) on residues, induct on
\(1\le t<q\). A gap between two of \(0,a,\ldots,(t-1)a\) on
the residue circle has length \(v<q/t\) for \(t>1\), since \(t\)
does not divide \(q\). Write \(v\equiv\pm ha\), \(0<h<t\).
Compute \(f(tv)\) by the integer small-product rule and then
by the induction hypothesis on \(h\) applied to \(ta\). Evenness
under negation cancels the sign, giving the claim. It follows
that \(f\) is zero or the quadratic bit \(\eta_q\). The latter
must kill \(-1,2,3\), forcing \(q\equiv1\bmod24\).
Subtracting \(\tau_q\) clears this row. The diagonal was forced
and so was every successive choice, proving the classification.

## Why the Fermat rows cannot all be invisible

Suppose now that \(P\) is composite and no pair (2) hits.
By the hypotheses \(2\le r=\omega(P)\le7\).
The restricted matrix \(D\) has rank at most \(r-1\le6\).
Each nonzero projected functional must hit primes in
\((e^{500},X]\) with reciprocal mass greater than \(10^{-5}\)
by the [prime tail bound](fermat-prime-tail.md).
In particular the projected prime vectors span the nondegenerate
space \(\lambda^\perp\) and \(D\) has positive rank.

Write \(S\) for the set of selected local forms in the classification.
The [reciprocal mass lemma](fermat-adjacent-minor.md#a-low-rank-combination-can-use-very-few-large-primes)
still applies to \(S\) with the rank of **the original matrix**,
even in the presence of arbitrary diagonal terms. Indeed the only
rows used in its CRT count are those at selected primes \(p\),
restricted to unselected primes \(t\). These labels are different,
so the entries are still \(\eta_t(p)\). The rank bound of six
still gives at most 64 patterns. The numerical bound in that proof
in fact gives
\[
       \sum_{\substack{p\in S\\p>e^{500}}}1/p
             \ \le\ 384(1181+85)2^{-40}<10^{-6}.
\]

If \(S\ne\varnothing\), a prime nonsquare \(t\) below its first
member \(p\) satisfies \(D(t,p)=1\). Indeed a positive nonsquare
below \(p\) has at least one prime factor with negative sign.
The row at this unselected \(t\) is supported on
\(S\cup\{t\}\). If \(S\) is empty, take any nonzero row, supported
on its own diagonal alone. In both cases the reciprocal mass of
its tail hits is at most \(10^{-6}+e^{-500}<10^{-5}\), a
contradiction. This proves (1).

## The ordered tensor statement

**PROVED under the hypotheses of (1).** Put \(W=\lambda^\perp\)
in the [projected sign coordinates](fermat-height-labels.md).
Each of the following two sets of tensors
\(V(x)\otimes V(x+1)\) spans **all** of \(W\otimes W\) over
\(\mathbb F_2\).

1. Take both \(x=j\) and \(x=-j-1\) for each positive pair
   \((j,j+1)\) from (2).
2. Take only **positive** fractions \(x\) from the
   [rational test list](fermat-adjacent-minor.md) and the extra
   \(x=a/q\) with \(5\le q\le X\) prime and \(1\le a<q\) odd.
   The numerator and denominator remain at most \(X\).

Thus one can prescribe any two nonzero linear functionals on \(W\),
even equal ones, and make the first give one at the first end and
the second give one at the second end of the same edge. Apply the
span assertion to their tensor product. More generally every nonzero
bilinear read has a hit. This does not prescribe two complete vectors.
Both lists lift to actual ordered odd Collatz steps with arbitrary
fixed removal exponent, using \(z\equiv x/3\bmod P\).
The dimension of the tensor span is \((r-1)^2\), including zero
when \(P\) is prime.

**Proof.** It suffices to rule out a nonzero bilinear form \(A\)
on \(W\) annihilating the list. Pull it back by \(V\) to a form
\(B\) on the formal prime labels. The tail bound makes the pullback
injective on forms. The argument for (1) used only the rank bound
and that any nonzero row is a nonzero functional on the projected
space evaluated on the prime labels. Both hold for this pullback,
whether or not \(A\) is nondegenerate.

For the integer list the second choice of \(x\) reverses the
pair, since \(V(-1)=0\). Thus \(A+A^{\mathsf T}\) annihilates
every pair in (2). It is symmetric, so the argument for (1)
makes it zero. Now \(A\) itself is symmetric and the same argument
applies again.

For the positive fractions, symmetry follows already in the formal
classification. Here are the details for arbitrary bilinear \(B\)
killing 2 and 3 on both sides. Comparing \(x=q,1/q\) still
forces \(B(q,q)=0\). Assume the smaller block has been cleared
by subtracting local forms. Write \(f(a)=B(a,q)\) and
\(g(a)=B(q,a)\) for \(a<q\). Taking \(x=a/(q-a)\) forces
\(f(a)=f(q-a)\) as before. Hence \(f\) descends to a character
modulo \(q\) by the circle argument above.

Now for every \(q/2<b<q\) take \(a=2b-q\), positive and odd.
The extra test \(x=a/q\) gives
\[
       0=B(a/q,2b/q)=f(a)+g(b).
\]
As \(a\equiv 2b\bmod q\), the character property gives
\(f(a)=f(b)\). Thus \(g(b)=f(b)\) on the upper half.
Every smaller positive label can be doubled into that interval
without passing \(q\), and both functions ignore doubling.
This clears the row and the column with the same local form.
Induction gives exactly the rational classification, so the
pullback is symmetric. The same tail contradiction finishes
the proof.

## Finite controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_adjacent_minor.py)
builds every permitted symmetric form as binary matrix coordinates.
For each prime cutoff through 241 it tests that the span of the
integer constraints has codimension exactly the number of possible
diagonal terms plus the number of surviving local forms. The ordered rational calculation allows all bilinear forms
on the same labels, and finds just the local forms surviving.
At 241 the two constraint ranks are 1271 (symmetric integer)
and 2597 (ordered rational). The four local primes are
73, 97, 193 and 241.

    python3 -B 04-computation/experiments/fermat_adjacent_minor.py
