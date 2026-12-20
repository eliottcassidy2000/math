# The first nonconstant hyperbola blindness is at degree q+2^r

[Euler's half-field formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c2d0c5acb3015a7bfc1a13b641f4e693a455b984/research/euler-project11-half-field-hyperbola-necklace-formula.md) counts the entire blind register for one special subfield. There is also a uniform **entrance threshold for blindness** that depends only on the span dimension, even though the final rank depends on its cyclic type.

Let q=2^g and let S be the Frobenius-stable binary span of the chosen hyperbola parameters, of dimension r≥1. Work in the [first mixed window](https://github.com/eliottcassidy2000/math/blob/f6eade4e13ac681af461b89e1bec730bd26b7928/research/project11-tame-hyperbola-mixed-defect-window.md), meaning line-even invariant binary functions of degree ≤q+C with C<min(q/2−1,2^ceil(g/2)). Modulo degree ≤q−2, the invisible dimension is

* just the constant trace-bit obstruction for C<2^r: one iff every parameter in S has trace zero, and zero otherwise;
* at C=2^r, if that cap lies in the window, **exactly two further bits** appear. They are supported on the single-position X and Y orbits of the marked-center polynomial. There are no other new blind bits at that cap.

Thus the first nonconstant defect appears exactly at q+2^r whenever this lies in the first window. If the threshold lies outside the window, the first assertion still holds throughout the window.

## Proof by a short orbit interval

The previous trace formula writes the mixed read as Tr(w P(s,t)), where w=z^(q/2) runs over the same Frobenius span S, and P has binary monomials with disjoint exponent masks and total degree ≤C. Consider a nonconstant simultaneous rotation orbit of its exponent pairs. It has full orbit size g: all occupied low positions fit in the short first-window strip, so the outer gap exceeds half a turn and is unique. Fix one active position in a reference orbit element. Every retained rotation when C<2^r sends that active position to one of positions 0,…,r−1. Therefore the shifts contributing to the coefficient at the reference element form a subset of a single cyclic interval of length r (with the order reversed when reading back to the reference). The coefficient is a binary combination of the corresponding conjugates of w.

If this coefficient is zero for every allowed parameter, it is zero on S by binary linearity. Rotate the interval of shifts to positions 0,…,r−1; equivalently apply an invertible Frobenius power to the putative relation. The resulting linearized polynomial has degree at most 2^(r−1)<|S|. It cannot vanish on S unless all its coefficients vanish. Thus the orbit is read without loss. For the constant coefficient the read is simply Tr(w) times the one mixed trace bit, giving the stated exception.

At C=2^r, the only newly allowed pairs are (2^r,0) and (0,2^r), so only the two single-position orbits can gain a relation. Each now offers all r+1 consecutive shifts. A nonzero relation exists there: the monic subspace polynomial of S is binary and linearized of degree 2^r. It is the unique monic relation, because subtracting two cancels that leading term and leaves degree <|S|. Thus precisely one bit is lost in each orbit; independence follows from their distinct named center supports. The annihilator fixes the coefficient pattern of those invisible orbit combinations, rather than merely determining their number.

## Two equal-size spans distinguish themselves at the first gate

Over F64, compare the [two dimension-two spans](https://github.com/eliottcassidy2000/math/blob/2b59aab56ec635f80c89287695911c83577a18b2/research/project11-hyperbola-frobenius-factor-ranks.md): F₄, and the trace-zero plane in F₈. Their nonconstant blind bits first appear at C=4 (degree 68). For F₄ the two invisible center polynomials are s+s⁴ and t+t⁴, using the relation Frob²+1. For the second span they are s+s²+s⁴ and t+t²+t⁴, using Frob²+Frob+1; the constant trace bit is already invisible as well. Thus identical dimension gives the same nonconstant entrance depth but not the same lost information. This gives a discrete example of the atlas distinction between the size of a local comparison and the actual marked carry it omits.

Scope: first-window observer kernels only; no degree-30 retraction or integral shtuka claim.
