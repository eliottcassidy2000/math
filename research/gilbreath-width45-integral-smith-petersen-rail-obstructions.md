# The width-45 read is saturated; the Petersen reflection is not its integral reflection

Inputs: [curried wheel rank](gilbreath-full-conductor-curried-rank.md), [Ogg square-sum/Fischer layers](../05-knowledge/results/cubic_ogg_cycle_ports_20261130/OGG.md), [Petersen seams](paley-nine-joint-seams-and-six-comparison-guard-budgets.md), [named 9/4 action](../05-knowledge/results/collatz_modular_multiplication_tournament_classes_20261127/README.md), [signed mixed Collatz rail](fermat-mixed-signed-table-rails-affine-crt-cylinders.md), [Bott marked radical](bott-joint-diagonal-gluing-marked-shadow-radical.md).

## 1. Remove proper margins integrally before testing torsion

On local unit residues put L_p=ker(sum: Z^(p−1)→Z), and base it by e_i−e_last for i=1,…,p−2. The dual read is the quotient Z^(p−1)/Z1, so the integer coordinates of the residual arc as a restricted linear read are **anchored differences** on each prime, not the centered array multiplied by its averaging denominators. Multiplying by those denominators prior to reduction can fabricate torsion. The rational rank of either presentation agrees.

The optimal CRT order 3,5,13,17,7,11 has saturated flattening images at **every cut**, of ranks 1,3,33,45,9. The other possible width-45 bottleneck (the {5,17} split) is saturated as well. In contrast the exceptional rank-134 flattening, {5,7,11} vs {13,17} with 3 on either side, has **one invariant factor 2** and all remaining invariant factors 1. Its rank drops to 133 precisely over characteristic 2. A different balanced flattening of rank 135, {5,7,13} vs {11,17}, is saturated. Thus no odd Ogg prime creates torsion at these cuts. This concerns the marked wheel, which uses six Ogg primes but is not defined by the full Ogg set or by the Fischer/Baby/Monster layer decomposition. See [Ogg's modular-curve paper](https://www.numdam.org/item/SDPP_1974-1975__16_1_A4_0/) for the original arithmetic notion.

Certificate: choose maximal minors by elimination over F_65521, with candidate columns in cyclic order j ↦ step*j+offset modulo the column count; in trial i use offset=11i²+7, step from (1,7,11,13,17,23,31,41,47), skipping noninvertible steps and transposing to put the smaller dimension in the rows. Masks below use bits for 3,5,7,11,13,17 in that order, with mask 14 using rank 134. The indicated initial minors, evaluated exactly by Bareiss elimination, suffice:
 
| Mask | Maximal minors (skip unused or noninvertible trials) | gcd |
|---|---|---:|
| 2 | −55,−8 | 1 |
| 8 | −4,−39 | 1 |
| 12 | 122175,−160703496,82564272,637808298,−20464467,16349688,6305790,155043292 | 1 |
| 14 | 34224126,−635556540,97496682,−28932264,153540900,−1803004 | 2 |
| 18 | 2152,−5429688,−792752,14546393 | 1 |
| 22 | −371257284,67906255536,4589294758,−15931891766,116706151500,−814894194,−275644592,438350929089 | 1 |
| 34 | 20394,−4435500131 | 1 |

Rank 133 mod 2 at mask 14 gives the lower divisibility bound, hence gcd exactly 2; the 134 rational upper bound is the null relation in the earlier rank note (the rational centered and anchored coordinate charts are invertibly related). For the width-45 order, bit 3 is a rank-one factor with a primitive entry, and transpose/complement gives the listed masks 2,18,12,8.

## 2. Petersen switch chains: same rational trace, different integer gluing

Take the 45 **unoriented** exchange edges of KG(6,2), the graph of the nine-clock containing the six Petersen deletions. On the two-prime end at either optimal-width bottleneck, reflection is represented on L_p⊗L_q. For a p-coordinate, negation freely pairs its p−1 residue addresses. The augmentation kernel splits integrally as Z_- ⊕ Z[C2]^((p−3)/2): for each nonbase pair subtract the corresponding vectors in the base pair, retaining the base antipodal difference. Consequently at rank 45 (p,q)=(7,11) or (5,17) the joint reflection module is **Z_+ ⊕ Z[C2]^22**. On individual prime axes the rational traces are −(q−2), −(p−2), while the joint trace is +1. The dual module gives the same comparison.

A symbol involution in S6 with 1,2,3 transpositions fixes 9,5,9 underlying exchange edges, respectively. So no unsigned exchange-edge involution matches that trace +1. On signed oriented 1-chains the fixed-edge counts (both endpoints fixed, endpoints exchanged) are (9,0),(3,2),(3,6). Now the double transposition **does** match trace +1, and the two rational representations have the same 23 positive and 22 negative dimensions. But its signed integral module is **Z_+^3 ⊕ Z_-^2 ⊕ Z[C2]^20**. Hence mod 2, rank(1+reflection) is 20 rather than 22. After inverting 2 the modules agree, before inverting 2 they do not. Equivalently the quotients of the full lattices by the sum of the integral ± eigensublattices are (Z/2)^20 and (Z/2)^22. Thus saturation of the wheel read and failure of integral equivariance with Petersen are separate tests. This is a 2-primary reflection defect, not the critical group of the Petersen graph or the exceptional flattening's Smith factor.

## 3. The 9/4 square multiplier can erase the counterexample without solving it

At an odd prime ℓ≠3, g=9/4 is a square unit. Transporting a diagonal root by x→(3/2)x changes the square target to g times its old value but leaves its sign-admissibility set unchanged. In particular 7 still admits only +2 after normalization. At 3, multiplication by g adds valuation 2, and the normalized unit squareclass after removing that valuation is unchanged. Here 3 still admits only −2, so there is never a shared normalized sign at 21.

There is nevertheless an exact **false positive** if the observer forgets the valuation. On modulus 3^e 7^f with e,f≥1, after j≥0 applications of g, the raw positive diagonal x²=2g^j has no roots when 2j<e (the unit equation at 3 is still nonsquare). When 2j≥e it suddenly has exactly **2·3^floor(e/2)** roots: its 3-coordinate becomes the zero-square equation, and the two unit roots at 7 still lift. The negative diagonal never has roots because 7 rejects it. For e=f=1, one step produces x²≡15 mod21, with roots 6 and 15, even though neither sign globally works for the normalized equation ±2. This is the exact depth price of losing the mark. It does not claim a physical Collatz orbit follows the signed rail or that a denominator can be discarded in the integer width computation.
