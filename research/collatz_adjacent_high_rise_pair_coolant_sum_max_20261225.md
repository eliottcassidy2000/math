# The surviving adjacent mixed-rise pair has exact two-site coolant tariffs

2026-12-25. Combines the [actual mod-nine coolant price](https://github.com/eliottcassidy2000/math/commit/9b454ef4fe2c12711a3c1850dd7e6c93ab788b80) with the peer high-rise difference fence (Plasma 1798222546338009 and 1798222574044159). At high grades the only very short pair is h,h+1, i.e. odd endpoints x,x+2. Here the prior x,x+1 minimax was the wrong shift.

For prime-to-three adjacent physical rising endpoints x,x+2, necessarily x=2 mod3 and x+2=1 mod3. This is also the only low-budget ordered residue pattern for shift 2; the other patterns include a zero residue and W=1.

**Maximum tariff:** inf_Z3 max(W(x),W(x+2))=11/16, uniquely at x=5/16. The exact local Haar and physical progression law is the same as the previous [three-site {z,z+1,z+3} compiler](https://github.com/eliottcassidy2000/math/commit/6c9d9bdf8ed85ba705f0ea919aaa4798c9735f4f), with z=x-1. Proof: the left endpoint starts B; if its next letter is A then x=5 mod9 and x+2=7 mod9, giving W(x+2)=3/4. If next is C then W(x)=7/8. Thus a pair budget below3/4 forces BB with remaining child u=(64x-11)/9 and left loss 11/16+(9/64)W(u). For epsilon<1/16, the budget W(u)<=64epsilon/9<1/2 forces u=1 mod3, hence x=5/16 mod27. The right endpoint starts ABA and W(x+2)<=75/128<11/16, so imposes no additional condition. Equality at u=1 is unique. Therefore
 Pr(max<=11/16+eps)=(1/9) F(64eps/9), 0<=eps<1/16.
For integer x in [1,H] count the single progression 9u=-11 mod64, 53<=9u<=64H-11, with the indicated W allowance.

**Sum tariff:** inf_Z3 (W(x)+W(x+2))=7/8, uniquely at x=-1 (other endpoint 1). To see this, examine the three allowed left residues mod9:
- x=2: W(x)>=11/16 and W(x+2)>=3/8, sum>=17/16.
- x=5: W(x)>=1/2 and W(x+2)=3/4, sum>=5/4.
- x=8: W(x)=7/8 exactly (BC), other endpoint in class1.
All other patterns have at least one terminal value1. Thus near the sum floor, for 0<=eps<3/16, exactly the last class survives, and the right loss W(x+2)=(3/4)W(v), v=(4x+7)/3, with v=1 mod3 implied by W(v)<=4eps/3<1/2. Consequently
 Pr(W(x)+W(x+2)<=7/8+eps)=(1/3)F(4eps/3).
Indeed the right residue1 cylinder alone has measure1/3, and the residual budget forces x=8 mod9. This is exact, not an independent-endpoint model. Equality unique at v=1, x=-1. Literal physical count is the progression 3v=7 mod4, 11<=3v<=4H+7 with W(v)<=4eps/3 (if odd x required, retain its parity via mod8).

## Combine with the actual adjacent high-rise rail
The surviving adjacent pair at depth d has h=-1,0 mod8^d, i.e. smaller x=-7 mod2*8^d, larger x+2=-5 mod2*8^d. Intersect either of the above progressions with this single exact dyadic congruence by CRT. For example if sum eps is low enough to force r A letters of W(v), then v=1 mod3^r; the remaining actual x has a unique residue modulo 3^(r+1)*2*8^d (when r>=1). A whole such residue period has at most one candidate before the remaining coolant test; finite heights follow by floor differences. Consecutive endpoints with distance 2 are no longer mispriced by the shift-one minimax. The standalone sum floor saves at least 3/8 relative to the coarse separate class-1/class-2 minimum of 0+1/2. Mod-nine per-site prices already capture that first saving, so one must not double count it; the exact progression compiler adds the finer low-budget restriction.

No claim that both starts occur as macro entries in a genuine cycle or that their two ascents meet later. The argument prices the possible paired register, not forward convergence.
