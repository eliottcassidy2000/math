# Seven local replacements rule out every degree-six half-modulus toggle

The [full-cap pooled bit](./weil-gilbreath-3977-minimal-pooled-bit-through-full-cap.md) distinguishes the isolated width-3977 parity flip using degree six in the pooled binomial moments. Its proof applies whenever every changed half-gap difference, in units of M, has magnitude at most seven. There is an exact next threshold *uniformly over residue templates*: a degree-six half-modulus toggle works through cap 9M, but already at cap 9M+1 some residue templates defeat **every** degree-six half-modulus toggle, irrespective of modulus. Allowing different coefficients on the thirteen blocks does not fix this. Degree seven always works at every cap.

## An odd local relation

All four profiles below have odd entries of magnitude ≤9 and vanish against binomial moments of degrees 0 through 3. Their (C₄,C₅,C₆) vectors in local block coordinates are shown.
```
p = (-3, 7,-3, 1,-9, 9,-1,-1)  -> (-14,-18, -8)
q = (-3, 7,-1,-7, 3, 1, 1,-1)  -> (-12,-14, -6)
r = (-1,-1, 9,-9, 1,-3, 7,-3)  -> (-14,-24,-14)
s = (-1, 1, 5,-9, 1, 7,-5, 1)  -> ( -4, -2,  2)
```
There is a seven-term projected relation: 3p−2q−r−s has all moment coordinates through degree six equal to zero. Translation by any block base preserves this relation. It can also be checked by direct substitution into the three displayed vectors and the lower-moment equalities.

Fix a linear read in moments through degree six, reducing modulo an even integer H (either in raw gaps or in M-units). If the read changes by H/2 for every isolated flip, then each block's contribution is constant as its permitted profile varies, by varying that block while holding the other twelve fixed. Both signs are possible, so that constant is either zero or H/2. Applying the projected relation within the block gives (3−2−1−1) times the constant equal to zero; thus the constant is zero. If the four profiles and both signs fit in all thirteen blocks, every block contributes zero, contradicting the target H/2. This argument does not require using one common weight on all blocks.

For sharpness uniform in the residue template, take least positive gap residues all equal to 1 on those blocks. The two representatives 1 and 1+M|p_j| (and likewise for the other profiles, reversing orientation when negative) show the relation fits at cap 9M+1. Below that cutoff each odd difference is at most 7M because the gap minimum is one, so the degree-six construction cited above works everywhere. For the actual residue template, the same negative certificate applies by cap 9M+75, using the recorded maximum least residue 75 in the forced stretch. No cooling certificate is asserted in that new higher-cap range.

## The seventh-degree replacement

At any cap, the local seventh binomial difference is just the last coefficient of the block, odd in M-units. The lower moments do not contaminate it modulo two under a translation by 8i: every coefficient of degree 1 through 7 in (1+Y)^(8i) is even. Thus a single pooled read C₇ changes by M modulo 2M for thirteen blocks. This is a one-bit parity-model statement for the specified isolated flip, not prime adjacency or an unrestricted Gilbreath test.
