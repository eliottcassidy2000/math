# The literal overlap of successive Collatz multiplication squares is a divisor Ferrers board

Use the [two signed table rails](https://github.com/eliottcassidy2000/math/blob/81ff5d1fcbc41ce4c6ab194267b9b84543a26f92/research/collatz-table-rail-coprime-gluing-ternary-long-joins.md). Put each table of odd size m on its centered integer square ([-h,h]^2), (h=(m-1)/2), writing products as centered residues. Take two successive full-step table sizes, relabel them m≤M, so gcd(m,M)=1. Identify cell addresses using the common integer axes, not by matching printed colors at unrelated addresses.

**Exact overlap.** On the smaller square, the two printed residues coincide **if and only if** the integer product (ij) satisfies (|ij|≤h). Therefore the agreement set in the positive 1/8 wedge is the divisor Ferrers board
    1≤i≤j≤h,   j≤floor(h/i).
The exact wedge agreement count is
    (sum_(i=1)^h floor(h/i) + floor(sqrt(h)))/2.
The full centered square has exactly
    4h+1+4 sum_(i=1)^h floor(h/i)
agreements, including the zero axes. In particular the simultaneous printed overlap has fraction asymptotic to ((log h)/h), not positive area density. The common integer multiplication sheet itself is much larger: all ((i,j)) on the smaller square have the same unwrapped raw product.

**Proof.** If the two centered outputs agree at a value r with |r|≤h, then mM divides ij−r. But |ij−r|≤h²+h<mM, hence ij=r. The converse follows because an integer in [−h,h] is also in the larger centered range. Count positive points below the rectangular hyperbola via the row lengths floor(h/i), restore transpose (the diagonal has floor(sqrt(h)) points), and restore the four signed quadrants and the zero axes. For the asymptotic, the floor sum equals h times the harmonic sum plus O(h). The same proof works for arbitrary moduli if their lcm exceeds h²+h. In the noncoprime case, remaining coincidences are precisely the product strips ij in [ℓ−h,ℓ+h] around multiples ℓ of the lcm.

**Where the needed bit lives.** For h≥2 the central marked readout ((h,h)) of the smaller table is outside the literal overlap since h²>h. The larger marked readout is outside the smaller square altogether. Thus shared printed cells alone cannot furnish the canonical Collatz transition at the seam. A lossless overlay keeps the common integer product P=ij plus the two exact quotient/centered-remainder decompositions (P=m q_m+r_m=M q_M+r_M). The Ferrers overlap is precisely the region where both quotient registers vanish. It does not erase the quotient precisely at the central cell where the orbit mark lives. This is a geometric reason to use the marked integer carrier when composing table transitions.

**Different initial ascent lengths.** The long-join rule also lets the plus and minus pure odd runs have different lengths s,t≥1. The corresponding endpoints are 3^s u−1 and 3^t v+1. The sharp least relative even delay is (3^{min(s,t)-1}): reduce the two landing equations modulo (3^{min(s,t)}), then lift their compatible congruences to the larger 3-power. All sufficiently large even common endpoints in that progression are actual legal landings. The exponential price depends on the shared depth, not the longer of the two ascents.
