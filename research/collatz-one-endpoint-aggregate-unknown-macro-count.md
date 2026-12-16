# One slope-one endpoint can count both the macros and their switches

The [slope-one aggregate](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md) reads a switch count at known macro length. For a redesigned bank, one endpoint residue recovers **both** an unknown number H of completed macros and the number J of optional switches, with 0≤J≤H≤M and a known bound M. Their positions are not recovered. The unknown length is the number of complete macros; the checkpoint must be at a macro boundary.

Use the same odd-hop packets A=(1,3) and B=(2,2). Their common affine slope is r=9/16, their intercept difference is d=2ε/16, and each occupies four shortcut steps. Fix L≥1 with 9^L>M. For a macro of ℓ≥L+1 packets, reserve a mandatory B exactly L places before the last packet, and allow an optional B in the last place. All other packets are A. Use the prime-to-six modulus
```
Q = (16^ℓ−9^ℓ)/7 > M(9^L+16^L).
```
The all-A macro is the identity mod Q: its slope is 1, and its intercept is 5ε Q/16^ℓ. Inserting the mandatory B adds d r^L; an optional last B adds d. Since the slope of every macro stays 1, a known starting receipt x and the final receipt y give
```
16^L d^(−1)(y−x) ≡ 9^L H + 16^L J (mod Q).
```
The right side is in [0,Q), so postprocessing uses ordinary integers. If two pairs give the same receipt, then 16^L divides their difference in H and 9^L divides their difference in J. Both differences are bounded by M, so both vanish. Equivalently decode H from the checksum mod 16^L and then recover J by subtraction and division. A choice of L and ℓ both O(log(2+M)) is possible, so the receipt uses O(log(2+M)) bits. The total macro-bank lag is 4ℓH and its actual broken gap count is 2(H+J). The known starting receipt can instead be forced by CRT.

For M=10 take L=2 and ℓ=4. Then Q=8425, the checksum is 81H+256J, and the 66 admissible pairs give distinct integers in [0,3370]. One can replay the complete enumeration by running two loops on 0≤J≤H≤10.

As in the original construction, all formal words lift to genuine finite positive Collatz paths independently of the odd receipt constraint. A head of one-halving odd hops can prepay the common contracts: each packet has total surplus debit 4log_3(2)−2, and all its partial surpluses are above its final surplus. For each chosen H, take just enough prepayment to finish with bounded surplus and enforce the same prescribed macro-start residue by CRT. This is a finite two-counter coding theorem, not a claim about unknown unrestricted excursions or a fixed escaping seed.
