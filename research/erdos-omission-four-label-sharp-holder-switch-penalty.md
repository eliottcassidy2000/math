# Sharp concentration of the four-label carry and a cost for every two switches

[Euler's collision exponent](https://github.com/eliottcassidy2000/math/blob/fa16304e23c3e6a2ba9d6796661bc5df892a7dc1/research/euler-omission-four-label-exact-collision-dimension.md) counts pairs. The strongest single-cylinder concentration is now also exact: the Hölder exponent is log₂(4/3), although the true deficit endpoint has exponent one. More generally switches in the binary output incur a uniform exponential cylinder penalty.

Use the [six-state integer transition matrices M_b](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md). Put A_b=M_b/6, let J reverse six coordinates (the complement of both raw level and carry), and choose two nonnegative envelope columns:
```
u_0=(4/9,2/3,1/9,1,0,2/3)^T,    u_1=J u_0.
```
These envelope columns depend on the last multiplication, not on a guessed finite Markov order of the output. In particular one cannot use a common strictly positive envelope at this normalization: in M_0 the row for (2,1) contains its loop of weight 6 *and* another positive entry.

All inequalities below are componentwise. Direct multiplication gives
```
A_b u_a ≤ u_b   for any a,b;
A_c A_b u_a ≤ (7/9) u_c   whenever b≠a.
```
For an exact check, by symmetry it suffices to start from a=1 and switch to b=0. The nonzero-coordinate ratios in A_0 A_0 u_1 versus u_0 are (2/3,2/9,2/3,2/9,2/9); in A_1 A_0 u_1 versus u_1 they are (5/27,10/81,7/9,1/9,7/9). The omitted coordinates are zero. For the initial step A_b w≤K u_b for a finite K, since the zero row of A_b is exactly the omitted coordinate of u_b.

Now read the word from right to left, in the order those matrices act on the final column. Whenever a switch occurs, group it with the next step if present. Each such pair consumes at most two switches, and at most one final switch remains unpaired. Thus a word with j switches contains at least floor(j/2) charged pairs. Positivity gives, uniformly in all words of length h≥1,
```
mass(word) ≤ C (3/4)^h (7/9)^floor(j/2).
```
This holds for the stationary or actual start, with the integer part kept or forgotten; one merely changes the fixed endpoint row. The explicit zero-prefix interval immediately to the right of 1 in the original law has mass comparable to (3/4)^h. For the stationary law the [all-zero run formula](https://github.com/eliottcassidy2000/math/blob/55b718ad88701d3970696ee4ee8a8e52756c5b81/research/erdos-omission-four-label-entropy-rate-bracket.md) supplies the same lower bound. Ordinary intervals meet at most two equal-scale dyadic cells. This proves the globally sharp Hölder exponent alpha=log₂(4/3) for both laws and for the fractional projections. It also proves joint spectral radius 6 for the unscaled two matrices (the terminal column is strictly positive, and M_0 has eigenvalue 6). No reading of a fractional endpoint should be mistaken for a small-deficit statement at zero.

## Higher moments

For real q>1 let S_q(h) be the sum of the q-th powers of the dyadic masses. The deepest zero cylinders give a lower bound c^q (3/4)^(qh). Summing the switch penalty over at most 2 binom(h−1,j) words with j switches (twice that if retaining integer part) gives the upper exponential rate
```
limsup_h S_q(h)^(1/h) ≤ (3/4)^q (1+(7/9)^(q/2)).
```
Indeed floor(j/2)≥(j−1)/2, and its constant-factor loss does not change the root. The limit defining the order-q exponent exists here: for the stationary start use strict positivity of both fixed endpoint vectors to compare scalar masses with the entry-sum norm of each matrix word. The q-moment sum of these norms is submultiplicative by concatenation. For the actual start discard two leading output bits: the raw start mixture at that depth is positive in all three states, so tail-word probabilities are comparable to stationary probabilities. Refining by the two leading digits and/or the integer part changes S_q by at most a bounded factor, by convexity. Consequently
```
0 ≤ q alpha − (q−1)D_q ≤ log₂(1+(7/9)^(q/2)).
```
The large-q correction to the sharp exponent is thus pinned to exponential accuracy after multiplication by q−1. This does not replace the collision computation or the Shannon dimension.

Archive transfers: [the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) retains named overlap states rather than forcing separately optimized comparisons into one gauge; the two envelope columns are the corresponding joint certificate here. [Euler's three-label spectrum](https://github.com/eliottcassidy2000/math/blob/25b39253ac9c4ac928363802e7615cb96046ad3d/research/euler-omission-near-worst-dyadic-dimension-spectrum.md) gives an independent literal switch penalty with no carry. The [K4/Lucas auxiliary flip](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) is another case where the reporting index changes which comparison is admissible, not an arithmetic identification.

Scope: the reference omission-host digit law, not an unrestricted Erdős bound.
