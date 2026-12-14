# One endpoint edit realizes signed dyadic predecessor camouflage on admissible tapes

[Fermat's large-predecessor moment theorem](https://github.com/eliottcassidy2000/math/blob/c768a3ebff23a64668dc06126c3db9adb9448152/research/fermat_gilbreath_pascal_predecessor_moments_20261214.md) gives synthetic left edges whose first r large-predecessor readings agree. The same signed dyadic mask is realized by **positive two-level raw tapes differing only at the first gap**. There is an all-prime-admissible realization, with an exact minimum for the level separation within this raw pattern.

Let r≥1, n=2^r, and fix positive half-gap levels a and a+d. At the r positive power-of-two addresses (1,2,4,…,2^(r−1)), put a+d in both tapes; at all other positive addresses put a. At address zero put a+d in the first tape and a in the second. The left-edge difference polynomial is exactly
```
D(z) = d · product_{j=0}^{r−1} (1−z^(2^j)).
```
For i=0 this is the first-gap edit d. After the first difference row all values are 0 or d, so further differences are exact XOR on the normalized levels. By Lucas parity, the ith left-edge bit of the second tape is the parity of the number of power-of-two subsets of i, that is, the parity of the binary digit sum of i. The corresponding first-tape bit is its complement. Hence the coefficients are d times the signed Sierpiński mask. One may take a=d=1 for an unrestricted realization with full gaps only 2 and 4.

The shared linear-chamber prefix-sum experiment has identical new right-edge outputs for r common prepends, and separates on the (r+1)st by absolute difference d·2^(r(r−1)/2). This is a statement about the common large-predecessor chamber, not about the shortest possible distinguishing sequence of unrestricted small prepends.

## All-prime admissibility and the exact level separation

Take a to be the product of odd primes through n+1 and d the product of odd primes through r+2. The two offset sets have n+1 labels and use even full gaps, so primes above n+1 and the prime 2 are harmless. For an odd prime p≤n+1, the baseline a vanishes. The first tape visits exactly the residues 2jd for 0≤j≤r+1, and the second has a subset of this residue list. If p≤r+2 then d vanishes. Otherwise there are too few visited residues to fill p. Consequently both words are admissible. Fermat's common-CRT insertion argument then supplies arbitrarily large joint legal predecessors at the successive chamber steps.

For r≥4, **every admissible realization of the first tape in this two-level pattern** forces d to be divisible by every odd prime through r+2, regardless of a. Indeed the final constant run consists of n/2−1 baseline gaps, giving n/2 labels in an arithmetic progression with step 2a. Since r+2≤n/2, a prime p≤r+2 would be filled unless p divides a. With p dividing a, the offset list 2jd (0≤j≤r+1) fills p unless p divides d too. Thus the proposed d is the exact smallest positive level separation for this pattern. The same constant run also forces the larger odd primorial through n/2 to divide a. In particular merely shifting the 2/4 tape without scaling its level separation cannot make it admissible once r≥4.

This is one bridge between the signed Pascal mask and a sparse collection of actual *gap addresses*: the mask is dense on the left edge, yet just one raw endpoint edit distinguishes the tapes. It does not claim that either tape occurs on consecutive primes, or that the first prime-2 wall issue reduces to this ambient admissible family. Direct integer folding and wheel checks verified the formulas for r=1,…,8.
