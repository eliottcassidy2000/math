# A fault-tolerant fixed-address bank indexed by largest prime factors

**Proposition.** At one full address, let the mask select a subset of positive factors (a_i>1); a guarded read returns the exact product of the selected factors in the guard. Let (B) be the greatest number of sites sharing the same largest prime factor. For every integer (D\ge1), there is a fixed bank of
```
O(B/log(2+B) + D)
```
guarded reads at that single address with report distance at least (D). Thus (D=2t+e+1) suffices for (t) wrong reports and (e) erasures. No change to the address is required.

This combines [Hadamard’s largest-prime decomposition](https://github.com/eliottcassidy2000/math/blob/fb6a8c040522d8698ecac0b860e77601edd976cf/research/gilbreath-fixed-address-exact-smooth-number-exponent.md) with [Parmenides’ high-fault antichain](https://github.com/eliottcassidy2000/abstract-structures/blob/dcf9850e3e133b1d29a1439459646a80d49c60e3/research/gilbreath-guarded-mask-high-fault-one-address-antichain.md). The crucial point is to reuse the same row indices for all groups. Neither using all-site random guards nor repeating Hadamard's bank gives this bound.

## A bank for each prime

Write (G_p=\{i:P^+(a_i)=p\}), and (w_i=v_p(a_i)>0) on this group. Independently keep bits in this group with probability 1/2 at each of (R) rows. For two different partial masks the valuation difference is the signed weighted sum (\sum_i w_i(x_i-x_i')g_i). If the difference has support size (k), flip the guard bits on negative signs. The resulting collision event is a positive-weight subset sum equaling a constant. Its solutions are an antichain, with probability (q_k\le\min(1/2,C/\sqrt k)).

Use (R=\lceil C_0(D+B/\log(2+B))\rceil). For (k\le\sqrt B), the number of differing patterns is at most (\exp(O(\sqrt B\log(2+B)))). Each pattern fails with probability (\exp(-cR)), by the lower tail for independent disagreements of probability at least 1/2 and (R\ge4D). For (k>\sqrt B), the failure probability is at most (2^R(CB^{-1/4})^{R-D+1}), using a union bound over sets of collision rows; this is (\exp(-c'R\log B)) for sufficiently large (B). There are at most (3^B) patterns. For (C_0) sufficiently large these two union bounds sum to less than one; bounded (B) can use repeated singleton reads. Each (G_p) can choose its own successful guard bank of length (R); there is no union bound over the primes.

## Glue the rows, not the measurements

At row (r), take the union of the (r\)-th guards chosen for all primes. For two distinct global masks let (p) be the largest tag on which they differ. Groups with larger tags agree, and smaller-tag factors contain no (p). Hence the (p)-valuation difference in each row is exactly the weighted difference for (G_p), and is nonzero in at least (D) rows. A nonzero valuation difference forces different exact reports. This is triangular separation, not independence of the observed products.

One decoder processes tags in decreasing order, subtracting the contributions already decoded. At each tag, the correct symbols still differ from reported symbols at no more than the original (t) rows (and (e) erased rows). Positive products are enough; label an invalid report such as zero as an arbitrary symbol at its faulty location.

## Scope

For the Gilbreath palette this saves a logarithmic factor on the largest-bucket term (B), and gives additive rather than multiplicative dependence on (D). Hadamard's smooth-number estimate for (B) still determines the leading smooth-number exponent. This proof does not settle a matching logarithmic lower bound, the best coefficient of (D), or any prime-gap assertion. It is an existence bound for exact guarded reads. Parmenides’ common-modulus argument preserves the entire exact output alphabet of the (4i) palette, so it preserves this new bank as well at that address; this does not claim a smaller modulus.
