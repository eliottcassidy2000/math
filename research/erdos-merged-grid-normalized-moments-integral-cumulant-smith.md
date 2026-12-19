# Integral cumulants give all stabilized Smith layers of a merged clock

[Paley's first surviving Smith layer](https://github.com/eliottcassidy2000/abstract-structures/blob/14bf998a9802eaf27f85b115f26e5b17802ae2cd/abstract-concepts/moonshine-merged-grid-first-surviving-smith-layer.md) admits an arbitrary-precision reduction, without restrictions on the axis size or moment alphabet. For q identical merged axes, each positive moment is divisible by q. After division the whole record agrees with the integral cumulant sequence of a single axis **modulo q**. In particular the next h normalized layers agree at any prime with v_p(q)>=h. This is a reduction to a one-axis cumulant matrix, not an explicit evaluation of all its Smith factors.

Write F=1+A for the exponential generating series of the one-axis moments m_r, with m_0=1. Use the integral divided-power basis X^[r]=X^r/r!, so merging q axes is taking F^q. The series A^k/k! is integral in this basis: its coefficient at X^[r] counts weighted partitions of r labeled positions into k nonempty unlabeled blocks, giving each block of size j weight m_j. Integer weights of either sign cause no problem. Denote this integral series by gamma_k(A).

In each positive degree the exact identity is
```
(F^q−1)/q = SUM_{k>=1} (q−1)(q−2)...(q−k+1) gamma_k(A).
```
Terms above q are zero. The first consequence is literal divisibility by q, including when q is not a prime power. Reducing modulo q turns the product into (−1)^(k−1)(k−1)!, so the right side becomes
```
log(F) = SUM_{k>=1} (−1)^(k−1)(k−1)! gamma_k(A).
```
Thus the cumulants, defined as the coefficients of log(F) in the divided-power basis, are integers and equal the normalized moments modulo q. If only h digits at p matter, every term with v_p((k−1)!)>=h drops out. This cutoff depends on p,h, not on moment order or the number of axes. At p=2,h=2, for example, the answer modulo four is gamma_1−gamma_2+2 gamma_3−6 gamma_4, with no higher terms.

Now pivot on the unit m_0=1 in a finite Hankel block. The remaining block has entries M_(i+j)(q)−M_i(q)M_j(q), i,j>=1. Its entrywise quotient by q is congruent modulo q to the shifted cumulant Hankel (kappa_(i+j)) because the product term still carries q after division. Let t=v_p(q). Consequently at every i,j truncation, all the Smith factors of the original block of valuation below 2t are determined as follows: one unit from the pivot, then add t to the cumulant-block valuations below t. This follows by Smith reduction over Z/p^t on the normalized block, or by comparing ranks and kernel sizes at each quotient p^j for j<=t. No claim is made about valuations at or beyond 2t from this reduction alone.

Exact integer convolution checked 1,080 normalized moment comparisons at p=2,3,5 and h=1,2,3 with four different integral moment inputs. The proof applies equally to grid corner walks and formal moment systems; it is not an identification of a general VOA object or a proof about actual prime gaps.
