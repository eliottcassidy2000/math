# The earliest two-gate folded setting at the penultimate sign

At P=2H≥16 with the negative reference (P−2,0), the earliest height where **two later gates on the same row, toggled together**, give the full mixed rank P−3 is **H−1**. The pair is (H−1,1),(H−1,H−1). The previously known [folded setting](https://github.com/eliottcassidy2000/math/blob/ce42828e9d8aad289edd65846848cfcc0c9835ae/research/gilbreath-folded-later-witness-four-read-bank.md) used height P−5.

## Lower bound and activation

Only earlier gate (1,1) gives an invisible mask touching source 1: any such gate has i=1 and odd u; to detect source 1 then forces a later column 1 (for u>1 the same restriction holds). More precisely **a later witness reaching source 1 must have column 1**, since all earlier gates touching it have i=1 and invisibility excludes column zero at the later row. Reflect to see that a later witness reaching P−2 must have column n−1 with n=P−1−w, w the later height. For two gates on a common row before H−1, these are distinct and their source windows [1,w+1] and [n−1,P−2] do not intersect. No earlier mask can bridge across those disjoint windows, so full even-interior rank is impossible.

At w=H−1, n=H. At columns 1 and H−1 the unsigned valuation is log₂ H≥3, and the penultimate sign activates both, since both indices are submasks of n−1. Their source windows are [1,H] and [H−1,P−2] and overlap only at H−1,H. An earlier row reaching both mod two is supported on this overlap, so the only such invisible gate is (1,H−1); it indeed reaches both (its shifts are H−2 and zero, both allowed by w−1=H−2). Folding therefore removes just this shared edge from the union of the two menus.

## Each window remains complete after deleting its shared edge

Use the left witness, with w=2^m−1. Put x=z, Y=1+z, and shift the source-window origin to 1. Its candidate polynomials are x^l Y^u with l & u=0 and (l+1) & u≠0. Here l=i−1; the first condition says l is a submask of w−u. Temporarily allow u=w in this purely algebraic family. We prove it spans all even masks on the w+1 window sites by induction on m.

Write w=2W+1. Even u=2v and odd l=2j+1 give the smaller family on the odd sites: the bridge reads j & v=0 and invisibility reads (j+1) & v≠0. These give the W-dimensional even subspace on odd sites. Odd u=2v+1 with l=0 gives Y^(2v+1), v=0,…,W. Their highest degrees are 1,3,…,w. They span the W+1 independent adjacent-pair vectors x^(2j)Y, since Y^(2v+1)=Y(1+x²)^v. The two spaces intersect trivially (the even coordinates distinguish the adjacent-pair coefficients). The base w=1 is the single adjacent pair.

In the physical left menu, the odd-site subspace is unaffected by removing u=w and the shared gate, as its heights are even. Replace the missing highest-degree adjacent-pair direction by x^(w−3)Y³ (gate (3,w−2)). This is the sum of the last two adjacent-pair vectors, has highest degree w, and is an allowed earlier gate because w≥7 and w−3 is divisible by four. Together with v=0,…,W−1 it gives the full adjacent-pair space without either missing gate. Reflection proves the same for the right window. Two full even-mask spaces on overlapping windows span the full even-mask space on their union, proving the claim.

At width 8, this argument cannot replace the overlapping edge because height three is not earlier than w=3. The pair has rank four there, as in the prior folded-bank note. This is frozen mod-16 paired transport, not prime perturbation or a fault-distance claim.
