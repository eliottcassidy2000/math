# Fractional triangle-rail slopes on every larger value grid

2026-12-10. **Proved.** Extends [Gauss's p²-site slope count](triangle_rail_singular_cells_fractional_newton_slopes_and_tanh_quotient_20261210.md) to p^a sites and resolves the slopes by reflection parity. These are statements about the operator, not which modes a particular rail excites.

For an odd singular prime p, let b be the zero multiplicity of its open Dirichlet cell and s=b+1. Take the cyclic grid with p^a sites, a≥2, and lift J to Z_p (use symmetric integer representatives if retaining reflection). There are N=p^(a−1) original boundaries. Let γ and η be the cell normalization and reflection constants in Gauss's note. On the zero primary part of J, exactly
    s(p^(a−1)−p^(a−2))
eigenvalues, counted with multiplicity, have valuation 1/s; the others have greater valuation or are zero. More precisely write M=p^(a−2). For each j=1,…,p−1, exactly sM of the eigenvalues λ have the reduction of λ^s/p equal to 2γηj. With the symmetric lift, this group splits into
    s·[(M−1)/2 + 1_(ε=(−1)^j)]
eigenvalues of reflection parity ε.

## Proof

The singular cell computation is local: its formula for J^s/p on the boundary quotient does not use a=p²-grid depth. On the N boundary sites, the normalized first digit is
    Dv(u)=γη·u[v(u+1)−v(u−1)] mod p.
At u divisible by p its row is zero. Between consecutive such sites, the open Dirichlet cell is precisely the restriction of the operator on F_p to functions vanishing at 0. As in Gauss's calculation, its tanh-coordinate eigenpolynomials K_j form a basis and have eigenvalues 2γηj; the j=0 constant is removed by the zero boundary condition and all other eigenvalues are distinct and nonzero. Thus there are M identical invertible cells, giving boundary primary multiplicity M at each 2γηj. The remaining boundary modes are zero. No Jordan block at zero arises in D itself: the boundary rows vanish, the cell blocks are invertible, and one can uniquely solve a zero vector from its values at the new zero sites.

Now fix a nonzero boundary eigenvalue α. The integral primary summand for the reduction of U=J^s/p at α is J-invariant; restriction to the boundary quotient is onto its α-primary space, by the compatible primary projections. On this summand U is invertible, so J^s equals p times a unit and the J valuation is 1/s. As in the small-grid proof, mod p every J-chain on it has length s: J^s=pU makes the cokernel of J killed by p, and its dimension equals the determinant valuation, which is 1/s times the dimension. The rank of the reduced J^(s−1) equals the boundary α-primary dimension. Indeed its cell amplitudes depend only on the boundaries and arise by v_u↦v_u+ηv_(u+1), which is injective on an α-primary space: its full kernel is either zero or constant, and constants have D-eigenvalue zero. Therefore the α-summand has exactly M chains of length s. Conversely any remaining normalized slope reduces to zero, making the underlying J valuation greater than 1/s. This proves the multiplicities.

For parity take symmetric representatives m and −m in the integer lift so that reflection commutes with J and U integrally. On the boundary quotient, reflection pairs the M new open cells except for one fixed cell. Each exchanged pair contributes one even and one odd dimension at α_j, and the fixed cell contributes parity (−1)^j by K_j(−u)=(−1)^j K_j(u). The chain-rank proof applies separately in each parity. In particular precisely half of the total minimal-slope eigenvalues lie in each reflection sector. For example the 18 valuation-1/3 eigenvalues over the 49-site model at p=7 become 126 on 343 sites, split 63+63.
