# A binary multiplication sub-board implements a selective Smith sign

[Gauss's selective coarse-shell sign](gauss_three_mask_binary_sign_gate_all_primes_20261210.md) removes the resonance gate at every prime, including 3, but its helper pivots need not be multiplication entries. [The weight-three CRT construction](hardy_binary_crt_gadget_for_weighted_smith_phase_20261210.md) stays in the full multiplication table and needs p≠3. A different CRT construction keeps a literal **square sub-board of one binary multiplication table** and implements the selective sign at every odd p, including 3.

## Address the shell pair itself

Let N=p^e, e≥5, and retain the original three product labels of valuations 2, 3, 4. Use auxiliary q=53 (q=59 if p=53), with generator g of F_q× and subgroup H={+1,−1}. We need at least 25 cosets; both primes have enough. If x has valuation i≤4, keep both CRT rows
```
(x, g^i), (x, −g^i).
```
If y has valuation j≤4, keep both CRT columns (y,g^(5j)) and (y,−g^(5j)). The chosen row and column lists have the same size. Shells above 4 are unused by all three original labels.

The product coset g^(i+5j)H identifies the ordered shell pair (i,j) uniquely because 0≤i,j≤4. For each pair with i+j in {2,3,4}, put exactly one CRT product label in the binary union: the original product target of valuation i+j, and auxiliary coordinate
```
+g^(i+5j) everywhere, except −g^12 at (i,j)=(2,2).
```
There are 3+4+5=12 CRT labels. Mixed-radix tags prevent a rule intended for one shell pair from acting on any other selected pair.

## Read the two characters

Over the coefficient ring Z_(p) with p odd, split each auxiliary two-coordinate fiber into constants and differences. The block for an allowed original cell is I₂ if its auxiliary sign is positive and the swap matrix if negative. Thus on the constant fibers the resulting binary sub-board is the original unsigned three-mask matrix; on the difference fibers it is exactly Gauss's signed matrix, with only the coarse (2,2) shell flipped. This uses an invertible basis change over Z_(p) since 2 is a unit.

The p-primary Smith factors of the sub-board are the union of the two local Smith lists. Subtract the known unsigned list to recover the ungated one. In particular at p=3 the unsigned data are gate-closed and independent of phase, while the difference fiber reads the full phase order at every precision. No extra integer weights or helper entries outside multiplication tables are used. The restriction is essential to this proof: it does not claim the same selective sign from the **whole** auxiliary multiplication table. At p=2 this character split is not integral, but Gauss's general square-board sign gadget still works there.
