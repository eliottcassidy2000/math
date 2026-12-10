# Sharp degrees for lift-independent Newton probes

**PROVED.** Arbitrary coding by integer-valued polynomials on a chosen
set of representatives extends to residue-only coding without another
query, but needs a larger universal degree cap. A binary antipodal
selector has a separate, smaller exact degree. The arithmetic is a
finite-difference form of the [Fleck–Weisman divisibility mechanism](https://www.impan.pl/shop/en/publication/transaction/download/product/82467#page=1);
no novelty is claimed for the classical congruence.

Let p be any prime, M=p^a with a>=1, and output modulo R=p^b with b>=1.
Every function f: Z/M → Z/R has an integer-valued polynomial
representative on **all** integer lifts, of degree at most
```text
D = M-1 + (b-1) L,       L=(p-1)p^(a-1).
```
This is the optimal universal bound: a point indicator attains it.
For the scalar-register setting M=R=Q=2^J, this says D=(J+1)Q/2−1.
In that setting every {0,1}-valued selector that gives opposite colors
to antipodes needs degree exactly JQ/2. Degree here means degree of the
least integer-valued polynomial representative modulo R, not a bound
for ordinary integer-coefficient polynomials.

## 1. The sharp periodic Newton cap

Let E be forward shift on periodic sequences, Δ=E−1. Work in
`(Z/R)[Δ]/((1+Δ)^M−1)`, with normal basis 1 through Δ^(M−1).
Assign a nonzero monomial cΔ^i weight i+L v_p(c). The reduction rule is
```text
Δ^M = -sum_(i=1)^(M-1) binom(M,i) Δ^i.
```
The coefficient valuation is a−v_p(i), since
binom(M,i)=(M/i)binom(M−1,i−1) and the latter binomial is a p-unit
(all digits of M−1 are p−1). Therefore each replacement of Δ^M
has weight at least M, and equality is attained only at
i=p^(a−1). Indeed valuation one forces i to be a positive
multiple of p^(a−1), and valuation at least two costs at least M
before counting the positive exponent i.

Reduction never lowers weight, and any surviving normal monomial
has weight at most M−1+(b−1)L=D. Thus Δ^(D+1)=0. At degree D
the only surviving path is to take the equal-weight replacement
b−1 times, ending in
```text
Δ^D = (-binom(M,p^(a-1)))^(b-1) Δ^(M-1)   mod R.
```
Its coefficient has valuation b−1. On the periodic point indicator
g of residue M−1, Δ^(M−1)g evaluated at 0 is 1, so Δ^D g is nonzero.

For any periodic f, choose integer lifts of Δ^i f(0) mod R
and put them on the Newton basis binom(x,i), i=0,...,D.
This polynomial is integer-valued on the integers, including negative
inputs. It agrees with f on 0,...,D by Newton inversion.
The two sequences both satisfy the same (D+1)-st difference
recurrence; its first and last coefficients are units. Thus
agreement propagates in both directions to all integer inputs.
Conversely every polynomial of degree below D has zero
D-th difference, so the point indicator gives the lower bound.

## 2. Every binary antipodal color has the same exact degree

Set Q=2^J, H=Q/2. For the top-bit selector f_0 (one on
H,...,Q−1, zero elsewhere), take the periodic point indicator
g of Q−1. Then Δ f_0=(E^H−1)g. The operator E^H−1 has
unique lowest-weight term Δ^H, of weight H: every interior
coefficient of (1+Δ)^H is even, adding weight at least H
besides its positive degree. With D=(J+1)H−1, it follows that
```text
Δ^(JH) f_0 = Δ^D g ≠ 0,       Δ^(JH+1) f_0 = 0   mod Q.
```
If f is any binary antipodal selector, the difference h=f−f_0
satisfies h(x+H)=−h(x) as integers. Write h=(E^H−1)k,
by setting k zero on the first half and k(x+H)=h(x) there.
Every term of Δ^(JH)(E^H−1) has weight at least (J+1)H,
so Δ^(JH)h=0. The displayed last nonzero difference is therefore
the same for every such f. Newton inversion gives exact minimum
degree JH. This gives a degree budget for the
[binary mark](https://github.com/eliottcassidy2000/math/commit/c3fe47361508f2eeece51de4dcea17da426a2992),
not for all tags with nonbinary output.

## 3. Transfer and finite control

The map is from any finite residue observer to a polynomial that
represents the same function on **all** lifts. It preserves every
modular coefficient and therefore the existing Fourier query alphabet
and any label codes over it. Conversely any input-lift distinction
is discarded; restoring it would require separate label data. In
particular the single-weight code by arbitrary Newton labels has
no extra query cost under a lift-independence constraint, and the
dense multiset probe that isolates one slot works with the same
degree cap. Neither statement says the optimal query code must use
that much degree.

Exact circular differences of the point indicator checked that the
D-th difference is nonzero and the next one identically zero for
p=2,3,5 and every a,b=1,2,3. For the binary top bit at J=2,...,7
the last nonzero orders at 0 were 4,12,32,80,192,448.
