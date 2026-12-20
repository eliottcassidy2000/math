# All two-digit Pascal carry parity resonances

This extends [Nemenyi's complementary-digit result](https://github.com/eliottcassidy2000/math/blob/fcf1abe6b75da16d9606b4d9c36ba4cb564e4e8e/research/nemenyi-gilbreath-fixed-row-carry-parity-resonance.md) to arbitrary ordered pairs. It concerns the exact Pascal carry register, not prime gaps or a proof of Gilbreath.

In base q >= 2 let a row repeat digits d,e from low to high for m blocks. For J uniform on [0,M], the parity bias of the subtraction borrow count is u_m/(M+1), where M=(d+qe)(q^(2m)-1)/(q²-1), and u_m=(L^m)_(0,0). Indeed, starting and ending in state 0 forces J<=M, and the signed borrow block is

    T_d=[[d+1,d+1-q],[d,d-q]],  L=T_d T_e.

Use centered digits x=d-(q-1)/2, y=e-(q-1)/2. Multiplying the two matrices gives

    det L=q²,   tr L=2q+4xy,   u_1=q+qx+y+2xy.
    u_0=1,     u_(m+2)=(2q+4xy)u_(m+1)-q²u_m.

## Exact repeated-root cases

* **Positive resonance:** xy=0. This occurs only in odd bases and means at least one digit is the middle one. Here u_m=q^m[1+m(x+y/q)]. Both middle digits give the scalar block qI; otherwise the linear term never vanishes. Already in base 3, digits 1,2 give 3^m(1+m/3). Thus a genuine Jordan term is possible at prime bases; only its *negative-root* version requires an odd composite base.
* **Negative resonance:** xy=-q. This occurs only in odd bases with a nontrivial factor pair. Here u_m=(-q)^m[1-m(x+y/q)]. Because x,y are integers of magnitude <=(q-1)/2, neither can have magnitude 1, so x+y/q=x-1/x is nonzero. Conversely every ordered factor pair of an odd composite q with factors >1 has both factors <=q/3 and gives two allowed digit pairs by assigning opposite signs. In particular square bases are not necessary: q=15, low-to-high digits 4,12 give (-15)^m(1+8m/3). Complementary digits recover q=9, d=1,e=7. No pair in an even base has a repeated root: 4xy is an odd integer there.
* Away from those boundaries one has a complex conjugate pair exactly when -q<xy<0. Its magnitude is q and its angle is **always irrational in units of pi**, not just in binary. Otherwise a root of unity would have rational integer trace after dividing L's spectrum by q; in the open complex regime this forces tr L/q in {-1,0,1}, hence 4xy in {-3q,-2q,-q}. In odd bases 4xy is a multiple of four and none of those numbers is; in even bases it is odd and all are even. Consequently u_m/q^m=A cos(m theta)+B sin(m theta) takes each sign infinitely often, with A=1 from u_0.

The all-digit algebra and repeated-root test were checked over 208,334 ordered pairs in bases 2 through 85. Direct signed enumeration over J agreed in 278 cases in bases 2 through 7 for one and two blocks. In prime bases the register is also the parity of the binomial valuation; this interpretation is not used for composite bases.
