# Exact denominator budgets for lift-independent residue probes

**PROVED.** Companion to the [sharp periodic degree theorem](periodic_binomial_interpolation_sharp_degree_20261210.md).
This concerns least coefficient denominator valuation, with no bound
on polynomial degree. Integer-valuedness on every integer is required.
Other primes in the denominators do not count towards this budget.

Fix period M=p^a and output modulus R=p^b, with a,b>=1.
For an arbitrary residue map f, let c_i=Δ^i f(0) as a residue mod R,
and use ν_p(c_i)<b only when c_i is nonzero. The least t for which
an integer-valued polynomial P, with p^t P having p-integral monomial
coefficients, represents f on all integer lifts is exactly
```text
max( {0} union { v_p(i!) - ν_p(c_i) : c_i != 0 mod R } ).
```
The maximum is finite by the periodic degree theorem. The model lets
odd denominators stay unrestricted when p=2.

## 1. Necessity and sufficiency, independently of the degree of competitors

For any monomial x^j, its i-th forward difference at zero is
i! times a Stirling number of the second kind, an integer. One can
see the factor i! by counting surjections from a j-set onto an i-set:
the alternating sum counts the onto functions, and every partition
into i nonempty fibers admits exactly i! assignments of fiber names.
For i>j the count is zero. The case i=0 is direct.
Thus p^t Δ^i P(0) is divisible by p^v_p(i!) in the p-local integers.
If c_i is nonzero, any integer congruent to it has the same
valuation, yielding the lower bound.

For the upper bound, choose integer lifts of all c_i and zero lifts
for zero residues. The truncated Newton polynomial agrees on all
lifts by the periodic degree theorem. Its i-th summand has monomial
denominator dividing i!, so its coefficient valuations obey the
claimed budget. Cancellation among summands is not required.

## 2. Sharp universal cost, including scaled slot isolators

Let L=(p−1)p^(a−1), and suppose all f values are multiples of p^h,
0<=h<b. Put D_h=M−1+(b−h−1)L. For a>=2 the exact worst-case budget
in this class is
```text
max(0, v_p(D_h!) - (b−1)).
```
A single slot of height p^h attains it. For a=1 the budget is zero
for every f, even without the scale condition.

To prove it, divide the map by p^h and apply the same weighted
reduction with output modulus p^(b−h). The i-th difference is zero
for i>D_h. Until then, any nonzero c_i has valuation at least
`h + max(0, ceil((i−(M−1))/L))`: a surviving normal term has degree
at most M−1 and weight at least i. When a>=2, the lower bound on
valuation increases only at i=M+jL, all divisible by p. Consequently
v_p(i!) minus this bound never decreases with i; its maximum
occurs at D_h. The sharp difference at D_h of a height-p^h point
indicator has valuation b−1. When a=1, use
v_p(i!) <= (i−1)/(p−1) for i>=1 (digit-sum formula)
and L=p−1, M=p. The difference bound already dominates
the factorial valuation. These arguments include the degree-zero
coefficient via the external maximum with zero.

For Q=2^J, the scalar single-slot probe takes h=J−2 and a=b=J.
Here D_h=3Q/2−1, recovering the exact denominator budget 3Q/2−2J
for J>=2. Its near-top Newton coefficients cannot be made cheaper
by adding higher-degree terms.

## 3. Exact denominator budget of every binary antipodal tag

Let Q=2^J, H=Q/2 and f be any binary antipodal selector.
Its exact budget is
```text
v_2((JH)!) - (J−1) = JH - s_2(J) - J + 1,
```
where s_2 is binary digit sum. The formula also gives zero at J=1.

By the periodic degree proof, Δ f_0=(E^H−1)g for the top-bit f_0
and point indicator g, and f−f_0 is of the form (E^H−1)h.
With weight cost H per factor 2, the i-th difference for i>=1
therefore has weight at least i−1+H before applying to g or h.
A surviving normal term has degree at most 2H−1, so the i-th
Newton coefficient has valuation at least
`max(0, ceil((i−H)/H))` when nonzero. Beyond i=JH it vanishes;
at i=JH it has valuation J−1 at x=0 from the sharp difference
identity with g at Q−1. On each block of H consecutive indices
the lower valuation bound is constant, so the maximum cost for
that block is at its upper endpoint jH. The endpoint costs
v_2((jH)!)-(j−1) are nondecreasing for J>=2: extending to the
next endpoint contributes at least one factor 2. Thus the last
coefficient attains the maximum, regardless of which antipodal
colors were chosen. This is a bound for representing the tag
itself, not for representing its scalar-law effect by some
different family of probes.

The practical distinction is between query count, polynomial
degree, and denominator budget. The general finite-difference
criterion computes the third directly from the chosen residue
function, even when only a special projection of its outputs was
originally used.
