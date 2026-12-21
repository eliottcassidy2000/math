# All even ranks: exactly two marked-clock orbits of nondegenerate invariant forms

Let A=F₂[t]/(t^(2r)). The centralizer of the marked Jordan generator J=1+t in GL(A) is the unit group A×, acting by multiplication on vectors. There are exactly **2^r** J-invariant nondegenerate quadratic forms. The centralizer has exactly **two orbits**, each of size **2^(r−1)**, with stabilizer of size **2^r**. The orbits are the two possibilities for Euler's [all-or-none middle valuation bit](https://github.com/eliottcassidy2000/math/blob/a31020ef2901fc41c0ec1c6ec5a45210eedbdc1a/research/euler-frobenius-all-even-rank-profile-dyadic-capacity.md). For rank 2r on a larger block, the same statement holds for forms pulled back from their radical quotient (equivalently q vanishes on its radical). This classifies forms and, wherever the full positive support is orientable, their marked and unmarked supports; it does not identify orientation orbits within a support.

## The tiny ring behind the alternating forms

Fix Euler's pairing B₀(x,y) given by the top coefficient of (1+t)^(r−1)x*y, where *=substitution t↦t/(1+t). It is alternating, invariant and perfect. Every invariant bilinear form is uniquely B_f(x,y)=B₀(x,fy) for f∈A: identify via the perfect pairing and use that an endomorphism commuting with one Jordan block is multiplication by its image of 1. Symmetry is exactly f*=f.

Put u=t²/(1+t)=tt*. The fixed ring as a vector space is
```
A^* = span(1,u,...,u^(r−1), t^(2r−1)).
```
Indeed these have distinct leading valuations and are fixed. A fixed element cannot have odd leading valuation i<2r−1: comparing with its star gives a nonzero leading coefficient in degree i+1, not cancellable by the higher terms. Subtract a suitable u-power when the leading valuation is even and continue. Each u^j gives an alternating form since B₀(x,u^j x)=B₀(t^j x,t^j x)=0. The exceptional top element fails alternation at x=1. Thus the invariant alternating forms are parametrized by F₂[u]/u^r; the nondegenerate ones are exactly its units, with constant coefficient 1.

For each such polarization there are two invariant quadratic refinements: prescribe q(t^i)=B_f(t^(i−1),t^i) for i>0, and choose q(1) freely. Polar and basis invariance then force the whole form. For r≥2 the distinguished middle bit q(t^(r−1)) is precisely the coefficient of u in f: the constant term contributes the coefficient of degree two of (1+t), namely zero; u contributes 1, and all higher terms are too deep. For r=1 the distinguished bit is simply q(1).

## Norms show there are no further marked-clock invariants

Multiplication by g changes f to f·g*g. The attainable norms comprise *exactly* those units of F₂[u]/u^r with u coefficient zero (for r≥2). They give alternating forms, hence lie in that ring, and comparison through t² shows their u coefficient is a+a²=0, where a is the t coefficient of g. Conversely for each 2≤k≤r−1, the norm of 1+t^(2k−1) has first nonconstant term u^k. Indeed the term t^(2k−1)+(t*)^(2k−1) starts in degree 2k, and its product term has higher valuation. Peel leading u-powers one by one to obtain every target norm. Thus the polar forms under this action have exactly two orbits, read by the u coefficient.

After matching the polarization, multiplication by 1+t^(2r−1) has norm one and changes q(1) by q(t^(2r−1))+B_f(1,t^(2r−1))=1 for r≥2. It therefore matches the two remaining refinements. For r=1 the two forms are already distinguished by the middle bit and the whole centralizer fixes both. Counting gives the claimed orbits and stabilizers. A unit on the radical quotient always lifts to a unit in a larger ambient block, so the same orbit result holds for the pulled-back family.

This explains the two named rank-four extremizers as the first nontrivial fiber of a general count: there are **2^(r−1)** named high forms at rank 2r, but just one high form up to clock-preserving linear relabeling. The two orbit types differ by the middle bit, while the upper corrections move by norms. This is a finite integral analogue of comparing one marked lift rather than many separately re-normalized lifts, and links the Ferrers carry, the involutive norm and the tournament converse distinction. No new halting reduction is asserted.
