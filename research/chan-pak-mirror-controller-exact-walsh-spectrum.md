# Exact Walsh spectrum of the signed mirror controller

[Euler's mirror controller](https://github.com/eliottcassidy2000/math/blob/d10dfc6c3d93ce821e71e962f2f483793dc0284d/research/euler-chan-pak-mirror-controller-tournament.md) is an unmarked tournament C on n mirror pairs, with one binary polarity per comparison and one additional seam polarity per pair. Keep C fixed and vary all these marks. The literal mirror-fixed path count F has an explicit Walsh spectrum: its nonconstant characters are exactly *marked linear forests with two selected edges per controller*. This computes the mean and variance and specifies precisely how simultaneous sign changes interact.

## Statement

Attach a formal terminal vertex ★, and regard the seam at pair i as an edge i→★, controlled by i. Ordinary edges are controlled by their tail in C. For a subset S of the ordinary and seam marks, let χ_S be the product of their signs, with each ordinary sign giving the arrow from its controlling pair when that pair is read with positive sign, and the seam sign giving the terminal arrow under the same convention.

A character has nonzero coefficient if and only if:

1. the edges of S form an undirected linear forest on the n+1 labels (isolated vertices allowed), with ★ of degree at most one;
2. every pair controls either zero or exactly two selected edges.

Write |S|=2k, b for the number of nontrivial path components, and ε=1 if ★ belongs to one of these, else zero. Then
```
[χ_S]F = (−1)^k · 2^(b−ε) · (n−2k)! .
```
For the empty set this is n!. The formula determines the entire function, not just its restriction mod 2 or a first derivative.

## Proof

Fix a proposed order of the n pairs, append ★, and assign representatives using independent signs x_i∈{−1,+1}. Each of its n required comparisons contributes an indicator (1+ε_e m_e x_ctrl(e))/2, where m_e is the mark, and ε_e=+1 if the step runs from controller to other endpoint, −1 otherwise. For the terminal comparison ε_e=+1. Sum the product over the 2^n representatives. Expanding eliminates exactly those subsets in which some controller occurs an odd number of times. In a single proposed path no controller can appear more than twice, and a controller selected twice uses its incoming and outgoing comparisons. Therefore it contributes a minus sign: its incoming step is against the controller and its outgoing step follows it. The factor 2^n from free representative summation cancels the n factors of 2 in the comparisons.

For a given set of selected marks to appear in an order, its edges must be a linear forest and ★ must be an endpoint if used. Each component must occur as a contiguous block. Contract all selected edges. There are n+1−2k resulting blocks; the ★ block is fixed at the end and has fixed orientation. The other nontrivial blocks have two orientations each. This gives 2^(b−ε)(n−2k)! orders. Every one carries the same sign, so there are no accidental cancellations and no further support conditions.

## Consequences

For independent fair marks, E F=n! for *every* controller and in both ambient parities. Parseval gives
```
Var(F) = sum_(S nonempty, admissible) 4^(b−ε) · ((n−|S|)!)² .
```
At degree two a pair of controller edges i→j,i→l contributes −2(n−2)!; a controller edge i→j paired with seam i→★ contributes −(n−2)!. Thus
```
Var(F) ≥ ((n−2)!)² [4 ∑_i binom(d_i^+(C),2) + binom(n,2)]  (n≥2).
```
The degree-two part depends on the actual outgoing stars, not on a quotient by the vertex count. More generally a flip set T changes precisely those Fourier contributions with |S∩T| odd. There are no degree-one characters. Simultaneously flipping all marks controlled by any one pair preserves the entire count (equivalently, relabel its two representatives).

F is a literal half-path count. To pass from literal paths to fixed rotation classes one still divides by the mirror centralizer as in [Shannon's fold](https://github.com/eliottcassidy2000/math/blob/831a716d0d68ac37f3315d32fe2a67f81594d460/research/chan-pak-converse-folding-arbitrary-tournament-symmetry.md). This Fourier result does not give Chan–Pak coverage or assert that a chosen controller realizes arbitrary signed spectra.
