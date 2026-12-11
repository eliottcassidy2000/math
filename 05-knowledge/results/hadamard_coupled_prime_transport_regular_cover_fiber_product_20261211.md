# A shared residue bit can halve the regular repair without changing any marked orbit

The [mixed polarized depth theorem](https://github.com/eliottcassidy2000/math/commit/4f036d57579e48746ebd152a136ee539753d1fc7) computes a local transport kernel. To glue at distinct primes one additionally needs to know the joint transport image, not just the two factors. The following finite result separates the missing datum from the marginal height or counting laws.

## Exact coupled repair formula

Let finite G_i act transitively on X_i, let K_i be the kernels, and let π_i:G_i→Q be surjections onto the same finite group. Use the joint transport H=G_1 ×_Q G_2. For a chosen marked point in each sector take stabilizers P_i and put A_i=π_i(P_i), B_i=π_i(K_i). Then:

* The number of sheets to carry the chosen pair of marks is |X_1||X_2|·|A_1 A_2|/|Q|. Here A_1 A_2 is a subset and can depend on the chosen relative pair.
* The least regular repair degree is [G_1:K_1][G_2:K_2]·|B_1B_2|/|Q|, independent of the mark.
* In fact its group is the fiber product of G_1/K_1 and G_2/K_2 over Q/(B_1B_2), not necessarily over Q itself. The relation survives in the observed transport only modulo all the quotient bits that invisible local changes can erase.

Proof: |H|=|G_1||G_2|/|Q|. The joint stabilizer has size |P_1||P_2|·|A_1∩A_2|/(|A_1||A_2|), giving the first formula. Since H projects onto both factors, the projection of a pair orbit onto either X_i is surjective. The kernel on that orbit is exactly H∩(K_1×K_2): an element fixing all pairs in the orbit fixes every point in each projection. The quotient map to the indicated fiber product is surjective because after reduction modulo B_1B_2, the difference of any two lifted Q-images can be adjusted using images of K_1 and K_2. This proves the other two statements. By Goursat this covers every subdirect finite joint image, without assuming independence.

## A marked 2–3 example over Z/12

At 2 take G_2=Sp₄(Z/4) acting on the 30 mixed depth-two marks (profile (0,1)), whose kernel of size 64 is scalar modulo 2 by the cited local theorem. Map G_2 to C₂ by the sign of its mod-2 permutation on the six odd quadratic refinements of the symplectic form. This map is onto: a transvection in e_1 exchanges just the pair with q(e_1)=0, q(e_2)=q(f_2)=1, and fixes the other four. The kernel of the mixed mark action is killed by this sign because it reduces to the identity in Sp₄(F₂).

At 3 take G_3=GSp₄(F₃) acting on its 40 projective lines. Its group order is 103680 and its action kernel consists of the two scalars, so the regular degree is 51840. Map it to C₂ by the multiplier (square versus nonsquare). Scalars are killed, but a line stabilizer surjects: for the line e_1, diag(I₂,t I₂) fixes that line and has nonsquare multiplier when t=−1, and all other stabilizers are conjugate.

Now use simultaneous transport subject to equality of these two signs. CRT realizes this as an explicit subgroup of GSp₄(Z/12) with multiplier 1 mod 4. Both marginals remain full. The arbitrary cover still needs 30·40=1200 sheets and the combined mark orbit is the full product. Thus even the exact joint distribution of uniform marks is unchanged. But the regular cover has degree

    11520·51840/2 = 298598400,

rather than 597196800 if one assumes independent prime transports. The shared quotient survives in both faithful actions and produces the factor two; the mark stabilizer at 3 hides the same bit at the point-orbit level.

This is a test for two-place comparison models, not a claim that an arithmetic Frobenius realizes this specific joint group. It distinguishes full marginals, all joint marked orbit data, and the regular comparison that recovers the transport action.

Replay: `03-artifacts/scripts/hadamard_coupled_prime_regular_cover_replay_20261211.js` checks the six refinements, the transvection sign, and exact joint degree arithmetic, using the previously computed dyadic kernel.
