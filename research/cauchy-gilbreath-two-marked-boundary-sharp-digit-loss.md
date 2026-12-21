# Two marked boundary cells: exact streaming reads and an unbounded extra-digit loss

This extends the [one-mark compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md). Read the cap-C source row right to left. The first two cells are v and u, both strictly between 0 and C, and every further cell is either 0 or C. We retain v and u. Let v_r be the rightmost old driver at depth r. Its update is
```
v_(r+1)=|v_r-w_r|,      w_r in {u,C-u}.
```
Here w_r is the adjacent driver in the cone with the rightmost source cell removed. The one-mark compiler on that cone gives w_0=u and arbitrary choices of w_r for r>=1: the map from extremal background bits to the phase stream is unit triangular. This matters for sharpness; the two possible continuations used below really exist as capped tapes.

**Odd C.** Keep v_0 and read each v_r only modulo 2. Knowing v_r, the two proposed magnitudes |v_r-u| and |v_r-(C-u)| have opposite parity, since u and C-u do. One parity bit picks the exact next magnitude, even if that magnitude is an extremal value. This is a streaming integer decoder with constant state for every odd cap, and it does not have to reconstruct the unmarked extremal tape. After the prescribed first step every parity continuation occurs when enough background cells are supplied.

At C=3, both thresholds are 1 or 2 and the output is in {0,1,2}. An odd driver is exactly 1. After an odd driver, the first even driver must be 0; consecutive evens alternate 0,2 until the next odd. The initial even run is fixed by v_0. Thus a compressed list of parity run lengths also suffices to reconstruct all magnitudes. This is not a claim that all input tapes with cap three have this decoder; the two marked cells and extremal remainder are hypotheses.

**Even C.** Put a=min(u,C-u), b=max(u,C-u). The absolute separation of the two candidate next magnitudes at state x is
```
b-a        if x is outside [a,b],
|C-2x|     if x is in [a,b].
```
Equal candidate magnitudes do not need to be distinguished. From x=|v-u| start a reachability search, closing under both folds. The least power of two giving an exact integer driver decoder for *every finite continuation* is 2^(1+max nu_2(D)), where the maximum is over positive separations D at reached states; it is 1 if there is no positive separation. Sufficiency follows step by step. For necessity, reach a maximizing state by an identical prefix, then choose the two branches. Their residues agree at the lower precision and the two integer outputs differ. Truncate the tape there, so future observations cannot repair the ambiguity. An exact finite algorithm uses at most C+1 reached states.

**Unbounded loss at the second mark.** For any k>=2 take C=2^k+4, u=1 and v=3. The first step is forced to v_1=2. The next output is 1 or 2^k+1 according as the first background entry is 0 or C. Even modulo 2^k the two whole three-row driver readings agree. Modulo 2^(k+1) always suffices by the separation bound (candidate separations are strictly below C, and 2^(k+1)>=C). In contrast, the inner one-mark stream has separation C-2=2^k+2 and therefore needs only modulus 4. For example, cap 20 yields driver words (3,2,1) and (3,2,17). This is a digit-depth obstruction, not a statement about probabilistic observation noise or where the tapes occur among primes.

## Archive transfers

- [Ternary strip and exact three columns](./gilbreath_prime_two_ternary_strip_exact_three_columns_20261215.md): keep a named boundary state and distinguish the magnitude environment from binary wall observations. The marked finite strip here is not a prime-2 wall certificate.
- [All-row Gray codebook](./weil_gilbreath_all_row_silent_full_gray_codebook_exact_span_20261214.md): a parity shadow can forget arithmetic placement. Here the odd-cap transition has distinct parity outputs at each named state, but the even-cap example creates two complete equal-residue prefixes that cannot be distinguished without the extra digit.
- [Cyclotomic seam digit loss](./fermat_cyclotomic_seam_digit_loss_20261213.md): the precision cost is the valuation of a signed difference, not just the number of surviving states. The relevant difference becomes state-dependent at the second mark.

Scope: an exact local driver decoder under an extremal-background certificate; unrelated to a uniform cap/reset or to upper-bounding the incoming height from a fixed predecessor.
