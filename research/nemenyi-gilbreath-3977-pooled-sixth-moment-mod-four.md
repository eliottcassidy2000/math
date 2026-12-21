# One pooled sixth moment detects the cap-4M isolated flip

Use the [width-3977 inverse at the second actual anchor](./littlewood-gilbreath-3977-isolated-apex-moment-obstruction.md) and the [cap-4M cubic construction](https://github.com/eliottcassidy2000/abstract-structures/blob/75f31a42f6ebdc0640f8b1d0f4317db2caad674f/abstract-concepts/tower-singer-single-read-and-gilbreath-third-moment-cap.md). In the same parity model, suppose the thirteen forced eight-gap blocks share exact moments of degrees 0 through 3 block by block and the sites share residues modulo the odd M=1155. At half-gap cap 4M, the isolated parity flip can additionally hide both pooled moments of degrees 4 and 5. But **if the pooled quartic agrees, the single pooled sixth binomial moment cannot agree**, even without requiring the pooled fifth moment. A single integral binomial moment is enough.

Divide the tape difference by M. Each coefficient in a forced block is ±1 or ±3. The only four degree-0-through-3 balanced profiles are ±A, ±B, where
```
A = (-1,1,3,-3,-3,3,1,-1)
B = (-1,3,-3,1,1,-3,3,-1).
```
A reproducible exact check of this finite step is below. Put X=1+Y. The Y^4,Y^5,Y^6 coefficients of the two local polynomials are respectively (-8,-12,-6) and (-4,-6,-4). Binomial moments are exactly these coefficients in the full tape polynomial. Place the origin at the first forced block, so translating each block multiplies by (1+Y)^(8i). Let a and b be the signed numbers of A and B blocks.

The pooled quartic gives 2a+b=0, since the local moments through degree 3 vanish. Thus b is even, and a is odd because there are thirteen blocks. Translation terms in degree 6 vanish modulo 4: 8i is divisible by four, and the coefficient in degree 4 is divisible by four. Therefore the pooled sixth binomial coefficient is congruent to -6a-4b ≡ 2 mod 4, in M-units. This cannot be zero. The same obstruction holds for ordinary sixth powers when lower pooled moments agree; the cleanest one-extra-read formulation without a fifth-moment assumption is the binomial read choosing six.

## One bit without a separate pooled quartic read

There is a stronger, single weighted read. If C_k denotes the kth pooled binomial moment of the *half-gap tape*, use C₄+2C₆. In the difference divided by M, each local profile ±A or ±B contributes 4 mod 8: their unshifted values are ±20 and ±12. Translation by 8i does not change C₄ and does not change the coefficient in degree 6 modulo 4. Thus the thirteen blocks change this single weighted read by 4M modulo 8M whether or not the pooled quartic matches. The two tapes share the residue of this read modulo M. Equivalently they have opposite parity of the quotient after dividing the read by 4M and taking the floor; adding 4M modulo 8M toggles this bit even when the residue inside the 4M interval is nonzero. This prescribes one pooled weighted bit, not two separate degree reads.

For simultaneous pooled quartic and quintic equality take the verified word **0002222212001** in the alphabet 0=A, 1=B, 2=-A, 3=-B, ordered from the first to last block. Using any fixed site-residue template, choose the two half-gaps in each position at its least positive residue and that representative plus the absolute profile coefficient times M; orient the change as prescribed. These are positive and bounded by 4M, and preserve the earlier residues and the blockwise moments. This certifies the parity counterexample; no integer cooling claim at cap 4M or consecutive-prime realization is needed.

```python
from itertools import product
from math import comb
A=(-1,1,3,-3,-3,3,1,-1)
B=(-1,3,-3,1,1,-3,3,-1)
neg=lambda v: tuple(-x for x in v)
P=[A,B,neg(A),neg(B)]
def mom(v,k): return sum(x*comb(j,k) for j,x in enumerate(v))
assert {v for v in product((-3,-1,1,3),repeat=8)
        if all(mom(v,k)==0 for k in range(4))} == set(P)
assert [mom(A,k) for k in range(4,7)]==[-8,-12,-6]
assert [mom(B,k) for k in range(4,7)]==[-4,-6,-4]
v=sum((P[int(c)] for c in "0002222212001"),())
assert all(mom(v,k)==0 for k in range(6))
assert mom(v,6)%4==2
```

The obstruction depends on the odd block count and the aligned eight-gap translation, not on a search over global sign patterns. It excludes a particular isolated change of a normalized apex, not a failure of the original prime-2 wall or a failure of prime adjacency.
