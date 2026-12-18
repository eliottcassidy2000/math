# The bounded spectrum of the three-prime vertex-star construction

[Littlewood’s three-factor full-unit-core construction](https://github.com/eliottcassidy2000/math/blob/55953d606e27cc78ae17b72980d126f47396b3cf/research/littlewood-pollock-three-factor-unit-all-even-arity-spectra.md) realizes any allowed additive length spectrum by choosing one cubic component per generator. Its lift can have uneven fibers: assign each abstract edge e a disjoint nonempty fiber of f_e physical magnitudes in its colour. Pull the sign bank back along this projection. Impose a cap q on each physical CRT label, and a cap h on each physical magnitude **per sign**. Both caps are simultaneous.

**Exact spectrum.** If C runs over the cubic components, let
```
M_C = min( min_(v in C) q product_(e incident to v) f_e ,
           min_(e in C) h f_e ).
```
Then the attainable magnitude-balanced lengths are exactly the integers of the form
```
sum_C |V(C)| m_C,       0 <= m_C <= M_C.
```
An absent cap simply drops the corresponding minimum. For example four vertex stars in K4 with uniform fiber size two give lengths 0,4,…,32 when physical labels must be distinct and magnitudes may repeat. Requiring physical magnitude uniqueness per sign as well gives only 0,4,8. With all fiber sizes one and only the label cap q, the formula reduces to using each generator at most q times.

## Necessity and exact gluing

A physically balanced trade projects to an abstract balance. As in the vertex-star construction, only oriented stars can participate, and each vertex of a connected component occurs the same number m of times. At vertex v there are exactly the product of its three fiber sizes possible physical star labels. On edge e each physical magnitude can appear at most h times on a given sign side, and their occurrences sum to m. This establishes both upper bounds.

For sufficiency fix any m up to those bounds. At each vertex consider the box of three incident fibers. Put a total of m tokens in the box with at most q per cell, possible by the first bound. For each coordinate separately flatten its one-dimensional marginal. If one slice has at least two more tokens than another, there must be a location of the other coordinates where the high slice has more tokens than the low slice. Move one token just at that location. This cannot exceed q, conserves every other coordinate marginal, and strictly decreases the sum of squared counts on the chosen coordinate. Process all three coordinates; each has only floor(m/f_e) and ceil(m/f_e) entries after flattening. The local lists may still differ at the two ends of an edge. Fix a common ordering of each physical fiber and permute coordinate labels locally to put the larger slice counts first. Both ends now have the *same entire marginal*, and have opposite signs. This gives physical magnitude balance and the second bound guarantees each count is at most h. Distinct vertex stars and disjoint components give disjoint physical label families, so every choice of the component multiplicities glues.

The flattening routine was run on all 6,192 cases with box dimensions 1–4, q=1–3, and total m between zero and full capacity. The argument works in any box dimension and gives the constructive certificate. It is a capacity statement about named magnitudes; full modular moments can cancel across distinct magnitudes at longer lengths, and no positive-integer Pollock estimate follows.

## Archive transfers

- [July even-degree/switching distinction](https://github.com/eliottcassidy2000/math/commit/0bba07ed994812b650ab743a4a539ca5d3591230) motivated distinguishing the parity mark from the physical incidence register. Here the entire integer marginal, not its parity, must agree at both ends.
- [October loop gauge and derivative](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c) suggested a local change that preserves every unaltered read. Moving along one box coordinate leaves the other margins literally fixed.
- [Biregular seven-colour gadget](https://github.com/eliottcassidy2000/math/commit/966e0e76a8f221e9175170b8fc475d27804cff9f) points to balancing degree but keeps a different physical mark. Here independently flat local degrees glue because their common ordering is free. Unlike the [majority-cycle cap](https://github.com/eliottcassidy2000/math/blob/033e411cf43675413c4eea462861f9f5e7bae383/research/cauchy-pollock-three-shore-joint-label-and-magnitude-capacity.md), the resulting finite lengths are bounded sums of several generators, not necessarily a complete interval of multiples of one number.
