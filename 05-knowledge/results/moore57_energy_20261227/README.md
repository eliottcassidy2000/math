# The degree-57 Moore test through 120 exceptional rows

**OPEN.** No degree-57 Moore graph or proof excluding all such graphs has been obtained here. The main result is a uniform gap in the finite-field formulation. A second result identifies exactly what the level-11 reading can see on the same matrix.

## The two scores that matter

Keep any [legal chart on four branches](../moore57_six_20261227/README.md), including all 218 specified matchings, with their six common projections on the same 2,968 exterior rows. On the 57 leaf contrast spaces over $\mathbb F_{71}$ take a symmetric $X$ with zero diagonal blocks, these prescribed matching blocks and $X^2+X=56I$. Equivalently use the [Fibonacci coordinate](../moore57_projection_20261227/ENERGY.md)
$$
                Y^2=Y+I,\qquad X=(15Y-16I)/17 .
$$
Extend $X$ by $J_{57}-I_{57}$ on branch constants. Sum the squares of the least signed representatives of all **ordered** exterior entries. For every such chart,
$$
   \boxed{\mathcal E=154336\text{ and the completion is binary},
    \quad\text{or}\quad \mathcal E\ge171518.}
$$
The [first argument](GAP.md) improves 167400 to 170382. The [row argument](ROWS.md) reaches 171518. An excess of at most $240\cdot71$ over the binary score allows at most 120 bad rows. A disagreement by a multiple of 71 forces other disagreements through shared columns. Keeping their signs and the actual rows witnessing them rules out all such disagreements. The remaining error must have rank one, and its trace cannot lift. The bounds leave open whether the second endpoint can be attained.

To establish existence it now suffices to find **one** field point below 171518. Nonexistence would follow from a lower bound above 154336 on **all** points across **all** legal charts. The proof of the gap assumes a positive excess, so it cannot supply that second conclusion. It does not identify the [rank-1,452 real projection problem](../moore57_six_20261227/PROJECTOR.md) with a reduction of that same rank modulo 71.

## Reading the level-11 polynomial on the graph

**PROVED.** Set $U=54X+62I$ on contrasts. This affine change is forced by sending $7\mapsto14$ and $-8\mapsto56$. The polynomial $u^2+u+3$ of the [level-11 operator](../moore57_eleven_20261227/TORUS.md) vanishes at both images modulo 71. With $P=(X+8I)/15$ one has
$$
                Z(U)=Z(56)I+(Z(14)-Z(56))P
$$
for every integer polynomial $Z$. This is polynomial interpolation on the two eigenspaces and uses no choice of eigenbasis.

In fact the action on **one input contrast** supported on a marked branch determines both readings. For a nonzero contrast $w$, its image on a different branch is $(Z(14)-Z(56))/15$ times a known permutation of $w$. The original branch gives $(Z(56)+8(Z(14)-Z(56))/15)w$. The first value determines the difference, the second determines the baseline. With the integer height $Z(2)$ these data distinguish every physical tournament profile through height 255 by [the all-order census](HEIGHTS.md).

The first collision of the scalar reading has an especially simple interpretation. For
$$
 A=(1+z)(1+12z+z^2),\qquad B=1+43z
$$
we have $A(2)=B(2)=87$ and $A(56)=B(56)$ in the field. Yet $A-B=z(z-2)(z+15)$, so
$$
                 A(U)-B(U)=-27P=55(X+8I).
$$
Only $A$ has a physical carry. The discrepancy therefore gives the **entire** adjacency action on contrasts, up to the displayed scalar and diagonal shift. On a binary solution its rank is 1,672 even after reduction. Over the rationals the contrast dimension is $57\cdot55=3135$ and trace zero gives the rank $8\cdot3135/15$. Reduction at 71 cannot increase the ranks of either complementary projector by the minors test. Since their ranks still sum to 3135, both ranks stay unchanged. This rank is on the full contrast space before fixing four branches.

This construction is a representation of the graph equations. Prescribing the difference on the unknown exterior tables would already require the missing data. Evaluating it on a marked input only recovers the two tournament readings.

## What an exact solution would have to break

All the following statements about graphs are conditional on a genuine completion. They do not assume that the indicated labels are intrinsic to it.

| Uniform condition | Consequence |
|---|---|
| [Balanced marks](STRUCTURE.md) on every branch, with preservation or reversal chosen separately on every pair | At least 880 of 89,376 leaf edges disagree |
| [Two completions on the same rooted tree](NORMS.md), aligned to maximize agreement within branches | Either identical after alignment or at least 1,597 old edges replaced |
| [Six-vertex tournament labels](SIX.md), independently chosen in every branch | At least 74,924 edges change packing polynomial and at least 24,738 cross the split by physical carry |
| [Five-cycles from the marks 1, 7, 21](PHASE.md) | At least 1,189 of the 1,378 exterior tables break the phase comparison, even with individually chosen powers |
| [Carry or triangle multiplication](PHASE.md), either direction | Across all 1,596 tables, at most 18,572 edges realize one of these polynomial comparisons |

The last estimate uses the incoming [compression on the 56 classes](../../../research/torus-56-moore.md) and adds entrywise nonnegativity. The [two explicit hostile charts](../moore57_six_20261227/README.md) illustrate why all six projections and the leading signs can still leave an obstruction. The new inequalities do not impose a global arithmetic labeling on arbitrary matching transitions.

## Which arithmetic moves survive

* [Physical carry](CARRY.md) gives the exact monic quadratic list, a general obstruction from the top coefficients and optimal small edits on the Fermat-height family. For an information set of odd size $H$, the full color quotient and the quotient after deleting the fixed object have sizes $u=(H+1)/2$ and $v=(H-1)/2$. They give $u^2-v^2=H$, $2uv=(H^2-1)/2$, $u^2+v^2=(H^2+1)/2$. Taking a product with three colors changes the parameters to $(u+H,v+H)$, exactly $H$ left steps of the primitive tree for $H>1$. The number $3H$ is the next odd leg under this operation. At $H=15$ this recovers [the triangle $(15,112,113)$](../moore57_eleven_20261227/SWITCHES.md) and the two quotient sizes 8 and 7.
* [The height inventory](HEIGHTS.md) shows the loss of information in the scalar chain $113\to57\to29\to15\to7$. At 113 every input carries formally to $1+28z$, absent at height 57. At 57 every input carries to $1+14z$, absent at 29. At 29 the target $1+7z$ is physical. At 15 even the height 7 is impossible. The [odd Collatz rule](../moore57_projection_20261227/RESISTANCE.md) triples at 15 and therefore differs from repeated polynomial carry.
* [Norm tripling](NORMS.md) classifies both possible paths in the Pythagorean tree. It gives the signed triple $(-1,5,-7)$, the $7\to21$ transition and precise extra hypotheses for the periods 168 and 456. Its primitive primes control iterates of $z^2-2$ through a trace identity. The filled Julia interval is connected, while the selected starting point 4 escapes over the reals.
* [Digit shifts](BOUNDARY.md) split the 48 missing states at 29 steps into sixteen orbits. Under the no-adjacent-ones restriction, a line first fills the plane at width 42. Closing the line leaves two states, both repaired at 43. Their parity obeys a characteristic-two doubling rule at the specified periods. The rule does not decide reachability.
* [Puncturing three five-cycles](PHASE.md) gives an exact 56-symbol model with $2^7=3^7=57\bmod71$. A common permutation model that keeps this seventh power exact matches doubling and tripling on at most 26 symbols each, with a simultaneous construction attaining both. The six divisibility labels from the Monster and Baby Monster order ratio retain a five-cycle and an extra incoming arrow. Only the cycle embeds equivariantly.

The [Pollock and odd-leg calculations](../odd_leg_fifteen_chanpak_20261203/README.md) and [circle and prime counts](../moore57_four_20261227/WEDGE.md) have their own witness requirements. This work gives no equivalence between Moore existence, Pollock, Legendre, Collatz, general tournament coverage and the existence of another Fermat prime. In particular a finite word realizing a residue supplies neither a prime nor an integral matching.

## Reproduction

The supplied Ye–Zhang manuscript motivated the distinction between grouping by readings and exact realization, as described in [SIX](SIX.md). No theorem about the complexity of polynomial factorization is required. The proofs here are written arguments with finite integer checks. No proof-assistant verification is claimed.

Run from this directory with Python 3.10 or newer and a C++17 compiler. The height inventory uses the shared generator and takes longer than the other checks.

```sh
set -eu
d=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$d/replay"
    diff -u "${f%.py}.out" "$d/replay"
done
c++ -std=c++17 -O3 independent.cpp -o "$d/board"
"$d/board" > "$d/replay"
diff -u independent.out "$d/replay"
```
