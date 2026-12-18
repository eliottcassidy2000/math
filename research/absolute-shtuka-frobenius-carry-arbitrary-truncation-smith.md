# Cyclotomic carry at arbitrary truncation lengths

The [full prime-power staircase](https://github.com/eliottcassidy2000/math/blob/bd2d3cebfd8cf28f060127efb0ca34b3097d2237/research/absolute-shtuka-frobenius-carry-full-smith-staircase.md) uses the special truncation N=p^a−1 after the free constant has been separated. The same argument gives a two-level contribution from every cyclotomic layer for **every** N>=p^a−1 at odd p, and for N>=3*2^(a−1)−1 at p=2. The original dyadic endpoint N=2^a−1 is also covered by the earlier theorem.

Put S_i=Z_p[X]/(((1+X)^(p^i)−1)/X), e_i=(p−1)p^(i−1), m_i=p^(i−1)−1, and write N=m_i+e_i k_i+rho_i with 0<=rho_i<e_i. For multiplication by X^N on S_a the layer i contributes

    e_i−rho_i slots of exponent k_i+a−i,
    rho_i slots of exponent k_i+a−i+1.

The original overlap cut out by X^(N+1) and (1+X)^(p^a)−1 has this torsion list plus a free slot. The length check is exact layerwise: sum over i of e_i*k_i+rho_i+(a−i)e_i=aN.

## Integral reduction

Use the same exact fiber product S_i=B ×_D O, where B=S_(i−1), O is the top Eisenstein chart, and D=B/pB=O/J with J=theta^m_i O. Normalize h=X^N/p^k_i. In O its component h_O generates J'=theta^(m_i+rho_i)O⊂J, and p^d O⊂J' for d=ceil((m_i+rho_i)/e_i), at most two.

The preceding layer ensures h_B∈p^(d+1)B. Indeed k_(i−1)−k_i=(p−1)k_i+1+floor(rho_i/e_(i−1)). This is at least three at odd p since k_i>=1. At p=2 in the advertised range k_i>=2, giving the same bound. Thus h lies in S_i. Choose an integral linear residue lift ell:O→B. Then L(o)=h_B ell(o/h_O) is well defined over the fraction field and lands in pB because p^d O⊂h_O O. The uniform shear (b,o)↦(b−L(o),o) takes the ideal hS_i to the relation for

    S_i/hS_i  ≅  [B/(p h_B B)] ×_D [O/J'].

More explicitly, take the second coordinate modulo J'. Changing a lift by h_O u changes its first coordinate by h_B ell(u), which is exactly the compatible relation. Surjectivity follows by choosing a marked representative and undoing L. The direct calculation of the kernel is the same: if o=h_O u and b−L(o)∈p h_B B, then (b/h_B,u) belongs to the original fiber product.

As an R-module this new fiber product splits over B/(p h_B B). To construct the section choose any R-linear lift B→O matching residues. It descends to O/J', since p h_B B is contained in p^d B. The remaining kernel J/J' is isomorphic to O/(theta^rho_i), hence is killed by p and has rho_i unit-length slots. Therefore after padding to the original rank and restoring the common p^k_i, the top layer gives e_i−rho_i copies of k_i and rho_i copies of k_i+1. The smaller chart's original list gains exactly one, as in the special staircase. The rank-e_1 base is an Eisenstein DVR and gives its two neighboring exponents directly. This proves the displayed formula by induction, without separating the cyclotomic components as unrelated lifts.

At p=3,a=2,N=9, the top layer gives five ones and one two, and the small layer gives exponents five and six. At N=8 the same formula gives six ones and two fives. The signed carry is sensitive to the truncation length, not only to the number of cyclotomic charts. This remains local, not global shtuka descent.
