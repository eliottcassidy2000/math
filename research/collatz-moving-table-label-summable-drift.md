# The moving table label has summable drift on every nonrepeating orbit

On either signed shortcut rail, let x_j>0 be the state, b_j its parity, M_j=4x_j+s its actual table label (s=+1 or -1), and A_j=3^(b_0+...+b_(j-1))/2^j. At every arrow the two parity cases combine into the **same** correction:
```
M_(j+1) = (3^b_j / 2)(M_j+s),
M_j / (M_0 A_j) = product_(t<j) (1+s/M_t).
```
This is a moving mark, rather than a telescoping count at one fixed multiplication cell. I prove the product converges to a finite strictly positive limit on every nonrepeating orbit, with universal upper and lower bounds on the normalized product, independent of the seed. In particular any nonperiodic positive orbit must have A_j -> infinity. Its odd-count surplus therefore eventually exceeds every fixed level, not merely on a positive proportion of prefixes. This does not rule out divergence.

## A power-saving occupancy estimate, independent of the seed

For each sign and any set S of positive states on which T_s^k is injective for every k>=0, one has
```
#(S intersect [1,X]) <= C X^(1-delta),
delta = max_(1/2 < beta < log(2)/log(3))
  min(1-beta log_2(3), 1-H_2(beta))
      = 0.034615558... .
```
Here H_2 is binary entropy. In particular S may be the states on a nonrepeating orbit or the states of one primitive cycle. No hypothesis about a first contracting prefix is needed.

To prove this, take k=floor(log_2 X). Shortcut parity words are in bijection with residues mod 2^k: after k symbols the affine slope is 3^o/2^k, so adding 2^k to the starting point changes the endpoint by an odd integer and toggles the next bit. Split candidates at odd count beta k.

- At most (X/2^k+1) sum_(i>=beta k) binom(k,i) integers in [1,X] have a high-odd-count word. The binomial upper tail count is at most 2^(k H_2(beta)); for example weight patterns by ((beta)/(1-beta))^i and bound by the binomial theorem. This contributes O(X^H_2(beta)).
- Low-odd-count states have endpoints at most (3^beta/2)^k X + (3/2)^k. Indeed the absolute affine correction is at most (3/2)^k-1: each step amplifies prior perturbations by at most 3/2 and contributes at most 1/2. The endpoints in S are distinct by the stated injectivity. Hence the low cohort contributes O(X^(beta log_2 3) + X^log_2(3/2)). The last exponent is smaller than beta log_2 3 here.

The optimal beta is the unique root H_2(beta)=beta log_2 3 in the displayed interval (about 0.609089768). This proves the stated bound. For a finite distinct prefix the identical argument works with an extra k at most, by discarding the last k times before applying the endpoint injection.

## The convergent drift and what it implies

On a nonrepeating orbit, sum_{t: x_t>=Y} 1/x_t <= C' Y^(-delta), by dyadic summation of the occupancy bound. Since |log(1+s/(4x+s))|<=C''/x for both signs and all x>=1, the logarithmic product converges absolutely, with absolute value bounded independently of the seed. Write its normalized limit as L_s(x_0)>0. The comparison
```
4x_j+s ~ (4x_0+s) L_s(x_0) 3^o_j / 2^j
```
follows. Hence for any nonrepeating orbit the affine term can never itself sustain escape when the bare multiplier keeps returning to bounded windows. In fact max_(0<=j<N) A_j >> N^(1/(1-delta))/(4x_0+s), since a prefix of N distinct states must hit a height of that order by occupancy. This is a record-growth lower bound, not a pointwise polynomial growth claim.

The same tail estimate applied to a primitive cycle of minimum x>=Y yields |log(2^k/3^o)| <= C Y^(-delta), independent of the cycle length k, by multiplying the label identity once around the cycle. This is a necessary cycle condition; it neither excludes all large cycles nor gives a height upper bound for divergent orbits.

## Bridges and comparison

- [Shannon's survivor height occupancy](https://github.com/eliottcassidy2000/math/blob/1df4e09eeaa6f7c86480ddb6bd8d44a1a66192e1/research/collatz-survivor-height-occupancy-and-odd-core-capacity.md) charges distinct integer heights at low surplus. Here the capacity bound counts distinct **future** endpoints of every low-odd cohort, using the dyadic residue bank only for high-odd cohorts. This upgrades a density screen to an eventual escape theorem for the multiplier conditional on divergence.
- [Dyadic marked clocks](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): the coarse multiplier, like a period read, is not the marked return; the quotient product keeps the omitted scale information and prices it.
- [Two independent transitions at 65](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7): residue multiplicity and geometric occupancy are separate transitions. Here the rare parity classes are charged in the input frame and the bounded slopes in the image frame.
- [Fermat/Bott signed lattice clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivates retaining the integer mark through the scale transfer. Shifting by s/4 is what makes the correction parity-independent in the actual table frame.
