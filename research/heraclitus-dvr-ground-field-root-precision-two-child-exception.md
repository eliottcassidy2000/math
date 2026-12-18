# Ground-field precision for split root packets: the two-child exception

This sharpens [Euler's local coefficient budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a76668c9e3a9aa713e8047292c3734a0f1a29321/sources/witt-symmetric-collision-dvr-precision-budget.md)
in a residue-field-sensitive case. [The geometric root-matching budget](https://github.com/eliottcassidy2000/abstract-structures/blob/b5a6d1e3bbee2d8c9e90d46cf1ae550f99a49d77/abstract-concepts/witt-two-moving-packets-exact-root-matching-precision.md)
allows roots over the geometric field. Here all competing monic
polynomials are required to split over the original DVR R;
their roots are integral. Write pi for the uniformizer.

## Exact pointwise formula for quadratics

Lagrange [independently established the two-child exception](https://github.com/eliottcassidy2000/math/blob/41963b23264fea0af75942cff89fde1cc8463377/research/witt-split-quadratic-exact-residue-field-precision.md)
and also separated the trace and centered-product digit budgets.
The full-residue-packet theorem below extends the mechanism beyond two roots.

Let P(Z)=(Z-a)(Z-b), s=v(a-b), allowing infinity. To determine the
unordered root residues at depth k from the two coefficients modulo
pi^N, the **smallest** sufficient N for this particular P is

    s <= k-2:                         k+s;
    s = k-1, residue field F_2:       max(k,2k-3);
    s = k-1, residue field size >2:   2k-1;
    s >= k:                           2k-1.

At k=1 all applicable cases read N=1. In particular the binary
two-child case saves exactly two digits for k>=3, compared with
the local root-count bound 2k-1. The saving is not about an
ambiguity in the sign of the squared difference. It uses that
the *whole split quadratic* has only two possible child residues.

For the ordinary upper bounds, apply the local budget to each
occupied residue: the cost is k+min(s,k-1). For the special binary
upper bound, put c=a. Both root candidates must be in
c+pi^(k-1)R whenever N>2(k-2), since for any root u outside this
ball the value P(u) would have valuation 2v(u-c)<=2(k-2),
contradicting P(u)=0 mod pi^N. Knowing the sum mod pi^k
then says that the two normalized child residues sum to 1 in F_2.
They must be 0 and 1, one of each.

For sharpness, replacing (a,b) with (a+delta,b-delta) preserves the
sum and changes the product by delta(b-a)-delta².
When s<=k-2 use delta=pi^(k-1): its valuation is k-1+s and its
root multiset changes at depth k. When s>=k use the same shift;
the valuation is 2k-2 and the roots leave the old child.
When s=k-1 and the residue field has size >2, use a unit times
pi^(k-1) avoiding both the zero shift and the swap shift modulo pi^k;
the product valuation is at least 2k-2. In the binary two-child
case and k>=3 use delta=pi^(k-2); the valuation is 2k-4 and the
new roots leave the old parent. For k=2 the two-child pair can
be replaced by the double root a at precision one; for k=1 no
coefficient digit cannot certify a multiset modulo pi.
These examples use split competitors in the very same ring.

## Full residue packets of any prime-power size

Suppose the residue field is F_q and k>=2. The reference split
polynomial has degree q, with all roots in c+pi^(k-1)R and one in
each of the q children at depth k. The uniform sufficient
coefficient precision, sharp in equal characteristic, is

    N = max( q(k-2)+1, (q-1)(k-1)+1 ).

First, evaluation at any competing root outside the parent gives
valuation q v(u-c)<=q(k-2), so the first term puts every competing
root in the parent. Substitute Z=c+pi^(k-1)U and divide by
pi^(q(k-1)). The result is monic and integral for both polynomials
because all their roots are in the parent. Under the second
precision requirement their positive-degree coefficients agree
mod pi: at coefficient U^j for j>=1, the original error acquires
the additional valuation j(k-1) before dividing. The reference
reduces to U^q-U. Therefore the competitor reduces to U^q-U+d.
If d!=0 this polynomial has not even a single root in F_q, let
alone q of them. The constant term is forced, and every child
has exactly one root. The geometric competitor over an extension
can evade precisely this last ground-field argument.

To attain both lower barriers take R=F_q[[pi]], translate c to 0,
and use the reference polynomial

    P(Z) = Z^q - pi^((q-1)(k-1)) Z.

The comparison with Z^q agrees through precision (q-1)(k-1)
but collapses all the children. The comparison with
P(Z-delta), delta=pi^(k-2), agrees through precision q(k-2),
since in equal characteristic the error is only the constant
-delta^q + pi^((q-1)(k-1))delta, of valuation q(k-2). Its
roots lie outside the old parent. Thus one less digit than the
maximum is not sufficient. For q=5 and k=5 this gives 17 exact
ground-field digits, versus the general geometric budget 25.

The quadratic formula was independently replayed for every integral
binary residue pair at depths k=1,...,5, including all competing pairs
at its threshold and one below. This is a statement about precision
of a symmetric read, not a claim that primes realize these local
packets or that the same budget holds for a specific Lean witness.
