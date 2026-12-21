# Local conjugation does not descend to the partial dyadic Picard ladder

In [Neményi's partial dyadic example](https://github.com/eliottcassidy2000/math/blob/68b710b378d8b5be41e4dac68a59986dea080c02/research/nemenyi-hodge-partial-dyadic-i-picard-ladder.md), the cubic field is defined by \(\theta^3-\theta^2-4\theta+2=0\), with quadratic register \(D=\mathbb Z_2[i]\). The local quadratic conjugation preserves that register and its norm. But it does **not** descend to the Picard group from depth \(e=3\) onward. A single explicit global unit proves the failure and computes both possible repairs.

Use the local relative unit group in the norm-adjusted coordinates \((t\,N_D(q),q)\) of the cited calculation. Conjugation \(\sigma\) fixes the first coordinate and sends \(q\) to \(\bar q\). Write \(L_e\) for this local unit group and \(H_e\) for the image of the global units and sign relations. The odd seam can be removed independently as in the original example. Put \(P_e=L_e/H_e\). Then:

| Slope depth \(e\) | Ordinary \(P_e\) | Largest quotient on which \(\sigma\) descends | Smallest comparison retaining both readings |
|---|---|---|---|
| 1, 2 | \(0\) | \(0\) | \(0\) |
| 3 | \(C_2^2\) | \(C_2\) | \(C_2^3\) |
| \(\ge4\) | \(C_4\times C_{2^{e-2}}\) | \(C_{2^{e-2}}\) | \(C_4^2\times C_{2^{e-2}}\) |

“Smallest comparison” means the image of \(x\mapsto([x],[\sigma x])\); no independent coordinates are invented.

## One norm detects the failure

In the quadratic register one has \(\theta\equiv3+9i\pmod{16}\) in the embedding with positive \(i\)-digit modulo 8. In fact the rational Hensel root is \(59\bmod64\), giving the real part \((1-r)/2\equiv3\bmod16\), and the imaginary square is \(17\bmod32\). The sign choice then gives \(9\bmod16\). For the two global units \(u=2\theta-1\), \(v=1-3\theta+\theta^2\), direct substitution gives
\[
 u\equiv5+2i,\qquad v\equiv11i,\qquad iv\equiv5\pmod{16}.
\]
The quadratic norm is \(N_D(u)\equiv29\equiv13\equiv5^3\bmod16\). The global \(u\) represents zero in \(P_e\), but its quadratic conjugate represents the class of \(N_D(u)\), since \(\bar u=N_D(u)u^{-1}\). Both have trivial norm-adjusted rational coordinate for this comparison: the local involution holds that first coordinate fixed.

Now \(5\) represents \(i\) in the quadratic quotient before the rational sign is imposed: \(iv\equiv5\bmod16\), and the depth-eight congruence lies in the fourth powers of the principal group, on which the graph character in Neményi's proof is trivial. Thus \(N_D(u)\) represents \(i^3\), generating the quadratic factor of \(P_e\) at \(e\ge4\); at \(e=3\) the same argument modulo 8 gives its nontrivial class in \(C_2\). The sign relation pairs the rational sign with \(i^2\) and does not kill this generator. One can check the residue calculation without lifting the Hensel root beyond six binary digits.

## Exact comparison groups

In any abelian group \(L\) with involution \(\sigma\), the largest quotient of \(L/H\) on which \(\sigma\) descends is \(L/(H+\sigma H)\). The two-output image is \(L/(H\cap\sigma H)\), canonically the fiber product of \(L/H\) and \(L/\sigma H\) over \(L/(H+\sigma H)\). Indeed two lifts agree modulo \(H+\sigma H\) precisely when they can be altered by one element of each subgroup to become one common lift. Identify the second quotient with \(P_e\) using conjugation. In this example conjugating the global subgroup moves only into the quadratic factor, because the first coordinate is fixed. The calculation with \(u\) fills that factor, so \(H_e+\sigma H_e\) kills exactly the quadratic contribution and leaves precisely the common rational cyclic factor in the table. The fiber-product formula gives two independent quadratic residues with the rational residue shared.

This is a global lattice-transport distinction whose local involution is perfectly well-defined. It is about the Picard group of this coefficient order and does not assert a conjugation law for geometric cycles.
