# One extra filtered Rule 30 row recovers the input almost surely

The [no autonomous XOR quotient theorem](https://github.com/eliottcassidy2000/math/blob/ee1c060f9814985d75ce5950fc91ade9e3af0065/research/rule30-every-nontrivial-finite-xor-filter-fails-at-every-stride.md) says the first filtered row P x cannot determine the next P F(x). In the opposite direction, the two rows jointly recover the original input almost surely under independent fair bits. The [ordinary Gilbreath difference filter](https://github.com/eliottcassidy2000/math/blob/6740f4f8412806cc04dbc2ebc4f4625d0040418b/research/eca-256-census-gilbreath-linear-factor-rigidity.md) has an especially sharp answer: its only collisions are the complement pairs of 2-periodic rows.

Normalize P=Σ_(j=0)^d p_j S^j with both endpoint coefficients 1 and d≥1; shifts are irrelevant. Given the entire first filtered row P x, every alternate input is x+k for one of the 2^d kernel rows. At any specified N consecutive sites of the second filtered row, the probability that *some* nonzero alternative survives is at most
```
(2^d−1) 2^(−floor(N/d)).
```
In this statement probability is with respect to the original iid input, not conditional on any chosen value of its filtered row.

Indeed Rule 30 in centered notation is F_i=x_(i−1)+x_i+x_(i+1)+x_i x_(i+1) over F₂. Thus
```
F_i(x+k)+F_i(x)=F_i(k)+k_(i+1)x_i+k_i x_(i+1).
```
In the filtered difference at output i the rightmost possible variable x_(i+d+1) has coefficient k_(i+d). A nonzero kernel row cannot have d consecutive zeros, by reversible linear recurrence. Select output equations for which k_(i+d)=1. Their distinct rightmost variables, in increasing order, give independent nonzero affine checks of the fair inputs. There are at least floor(N/d) such checks. Union bound over the finite kernel yields the claimed rate. Sending N to infinity proves almost-sure recovery without any assumption that the first filtered row is itself independent of the second.

For P=1+S the only alternate is global complement. The discrepancy in the next filtered row is
```
(1+S)(1+x+Sx) = (1+S²)x.
```
Thus N consecutive checks have exact collision probability 2^(−N), by the same triangular argument. Both entire filtered rows coincide exactly when x is 2-periodic. This gives a precisely sized repair for the orientation erased by one Gilbreath parity difference, rather than trying to make that difference evolve autonomously. It concerns arbitrary background rows and does not resolve the stationary single-seed prizes.
