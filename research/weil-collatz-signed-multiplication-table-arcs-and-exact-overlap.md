# A signed one-outgoing-edge Collatz graph made from distinct multiplication tables

Give each signed integer x exactly one outgoing arc. Its label is the multiplication table modulo m=|4x+1|. Thus x=0 uses the one-entry zero table, the positive side uses precisely the moduli 1 mod 4 (starting at 5), and the negative side uses precisely the moduli 3 mod 4. No table size occurs twice. We give an exact mark for the outgoing arc, the largest literal non-wrapping overlap, and a limit on what any finite diagram can certify. The positive Collatz conjecture is not proved or disproved here.

## Read the arc from two cells of the table

Use the standard signed Collatz map T: halve at an even x, and take 3x+1 at an odd x. For x=0 set T(0)=0. For x≠0, mark the row indexed by x modulo m and mark the appropriate multiplier:

- If x is even, use 2⁻¹ modulo m. Lift the product to [0,m−1] on the positive side and [−m+1,0] on the negative side. It lifts to x/2.
- If x is odd, use −1 modulo m and the same side-dependent lift. The product −x differs from 3x+1 by exactly 4x+1, so it lifts to 3x+1. That value really is in the indicated interval: for x=n>0 it is 3n+1≤4n; for x=−n<0 its magnitude is 3n−1≤4n−2.

Consequently, writing n=−x on the negative side gives n→3n−1 on odd n and n→n/2 on even n. The requested first arcs are exactly

    n        1   2   3   4
    table    3   7  11  15
    target   2   1   8   2

on that side. In the positive sheet the known loop 1→4→2→1 uses labels **5,17,9**. The labels **3,7,15** are already used at magnitudes 1,2,4 on the minus sheet; using them again on the positive loop would violate distinct table sizes. They can instead be shown as paired labels across the central seam at those magnitudes. The minus sheet's first loop is 1→2→1; another loop is 5→14→7→20→10→5. Zero is a separate fixed vertex; attaching arrows from the nonzero cycles into zero would change the functional graph. In a drawing the two populated sheets can nevertheless meet along the zero-table spine.

## Literal squares overlap; arithmetic quotients across an edge do not

Display each table by centered representatives, with rows and columns indexed from −(m−1)/2 to (m−1)/2, and align equal integer addresses. For distinct odd moduli m,n put H=(min(m,n)−1)/2. A shared centered integer rectangle indexed by [−A,A]×[−B,B], A,B≤H, has **all cells equal if and only if AB≤H**. The included cells then literally belong to one ordinary integer multiplication table, and the origin is the common one-cell table.

For necessity, when AB>H, take y=B and x=floor(H/B)+1, so H<xy≤2H and x≤A. The smaller table wraps once. The larger table either does not wrap or wraps once by a different modulus, so that cell differs. In particular the maximum common centered square has radius floor(sqrt(H)). Aligning displayed integer cells is not the same operation as identifying rings.

For the ring comparison use the signed coordinate m_x=4x+1 before absolute value. Between successive vertices the relation is either 2m_(T x)=m_x+1 (even) or m_(T x)=3m_x+2 (odd). Thus gcd(|m_x|,|m_(T x)|)=1. The biggest common unital quotient between the adjacent tables is the trivial one: every unital map from Z/m to a quotient ring forces that ring to be Z/d with d dividing m. This is why the useful gluing is through *named cells and lifts*, not a nontrivial common residue ring on every neighboring arc.

For a longer raw branch word with h halvings and o odd steps, compose the two affine modulus formulas to obtain

    2^h m_(T^k x) = 3^o m_x + D,

where D depends only on the word. Starting at D=0,h=0, a halving adds 2^h to D and increments h; an odd step replaces D by 3D+2^(h+1). Therefore the largest endpoint ring overlap is exactly

    gcd(|m_x|,D).

For two steps, HH gives D=3, HO gives 7, and OH gives 3 (OO is impossible). For every nonempty admissible branch word, **every divisor of the odd part of D** occurs as an endpoint quotient on infinitely many starts on each sheet. Indeed a finite word is constant on a cylinder mod 2^(h+1) containing a realizing input; intersect that cylinder with 4x+1≡d modulo the odd part of D for the requested divisor d. Both signs have arbitrarily large representatives in absolute value. For an all-halving word D=2^h−1, so long endpoints can share a very large table even though every intervening adjacent pair has only the zero quotient.

## A rigorous stopping point: finite routes do not fix the eventual cycle

Put S(x)=(3x+1)/2 on odd x and S(x)=x/2 on even x. This shortcut only joins an odd arc to its forced following halving. Use the standard [finite parity-vector encoding](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=6). If a length-k shortcut word contains o odd steps, its affine formula is
```
S^k(x) = (3^o x + C)/2^k .
```
If o>0, then C is a unit modulo 3: the last odd step fixes C modulo 3 as a power of 2. Given any fixed nonzero signed integer a coprime to 3, there are infinitely many positive powers 2^r for which
```
2^(k+r) · a ≡ C (mod 3^o).
```
Here 2 generates the units modulo 3^o: its order modulo 3 is two and v₃(2²−1)=1, so successively cubing increases the valuation by one. For o=0 the condition is empty.

For each such r, formally run the prescribed word backward from a·2^r. The resulting initial value x=(2^(k+r)a−C)/3^o is integral. Every intermediate reverse step is integral as well: a nontrivial power of 3 in a denominator cannot be canceled by either reverse map y↦2y or y↦(2y−1)/3. The reverse even map produces an even predecessor and the reverse odd map an odd one; so forward iteration follows the **actual** prescribed word. As r grows these starts have the sign of a. The continuation from a·2^r is just r halvings to a. In particular on either sheet *each nonzero cycle's basin realizes every finite admissible parity prefix* (choose a unit on that cycle, such as the successor of an odd step). On the minus sheet this applies to both already known distinct loops above. It does not say that a whole observed finite path with all **integer vertex labels** fixed can branch, nor that arbitrary odd residue conditions can be combined with the chosen tail. It says that a finite *parity word* by itself cannot select the eventual cycle. A proof on the positive sheet must impose global arithmetic or a descent argument, not just synthesize legal finite paths.

## Inheritance

The previous [weighted odd table](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_odd_table_weighted_inverse_20261130/README.md) keeps exact 2-adic valuations before weighting rows; this construction instead labels the unaccelerated integer arcs by distinct sizes. The [blue-gate reconstruction](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/blue_gate_collatz_octant_20261130/TABLE.md) preserves marked layer transport rather than silently assigning time dynamics to one residue graph. The [signed Fermat norm chart](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/research/fermat-offset-collatz-signed-table-and-bott-resonance.md) selects a sign at an odd-target seam via extra arithmetic. Here we use the two signs on the same signed line without asserting a Fermat or Bott descent theorem.
