# Four surviving pair products never fit two channels, at any prime

Let c_1,…,c_4 be marks modulo p^k with v_i=v_p(c_i) and all six v_i+v_j<k. No factorization K=AB through two channels can satisfy K_ii=c_i and K_ij K_ji=0 for all i≠j. Exactly three channels are required: the width-three signed Pascal block handles up to six marks. The result includes primes where the [equianharmonic Plücker test](https://github.com/eliottcassidy2000/math/blob/010365e7ec5892322fdf34f8d74a1a67cc842eca/research/rh-witt-four-nonunit-taps-plucker-two-channel-obstruction.md) has a root. The missing condition is the integrality of the comparison between the two normalized configurations.

## Normalize the two quartets separately

Take lifts to Z_p of A,B, and let α_ij be determinants between the rows of A, β_ij between the columns of B. Cauchy–Binet and pair vanishing give
    v_p(α_ij)+v_p(β_ij)=v_i+v_j.
All minors are nonzero. Set X=α_12α_34, Y=α_13α_24, Z=α_14α_23. The exact Plücker relation X−Y+Z=0 forces the minimum of their valuations to repeat. The primed relation for β forces the maximum of those same valuations to repeat, because valuation of each primed product is the fixed sum Σv_i minus its unprimed valuation. Thus all three valuations agree, and likewise for the primed side.

Over Q_p put the first three projective rows of A at (1,0),(0,1),(1,1), and scale the fourth to (1,t). This is possible since every pairwise minor is nonzero. In the normalized projective chart equality of valuations of X,Y,Z is unchanged: every product receives the same total scale from the four row scalings and two basis determinants. In those coordinates the three products are t−1, −1, −t, up to the fixed order of indices. Hence t and t−1 are units. All four normalized rows have distinct directions modulo p. Do the same to the columns of B. Write
    A = diag(λ_i) A₀ S,   B = T B₀ diag(μ_i),
with A₀,B₀ the normalized matrices and S,T invertible 2×2 over Q_p. Every two-row or two-column determinant in the normalized charts is a unit.

## The comparison has no pole

Put d=v_p(det(ST)), and l_i=v_p(λ_i), m_i=v_p(μ_i). The Cauchy–Binet valuation identities give
    (v_i−l_i−m_i)+(v_j−l_j−m_j)=d   for every i≠j.
Thus all four terms equal a common integer h=d/2. Let N=p^(−h)ST. Its determinant is a unit. Define H=A₀ N B₀. The original diagonal and pair conditions imply
    H_ii ∈ Z_p^×,    H_ij H_ji ∈ pZ_p.
Indeed K_ij=(p^h λ_i μ_j)H_ij, and the scalar in the reciprocal product has valuation v_i+v_j<k.

Suppose N has a pole, of order e>0. Then p^e N is integral with at least one unit entry and its determinant has valuation 2e, so after reduction it is a nonzero rank-one matrix u vᵗ. The i-th diagonal of A₀(p^e N)B₀ reduces to zero for every i, since it equals p^e H_ii. But a nonzero linear form misses at most one of the four distinct row directions, and at most one of the four distinct column directions. Their rank-one product can therefore vanish at no more than two diagonal labels. Contradiction.

So N is integral; reduce H modulo p. This would be a two-channel field matrix with four unit diagonals and zero reciprocal products. Its four projective column directions are distinct, since a proportional pair would violate reciprocal vanishing. Each row can annihilate at most one of these projective points, so at most four off-diagonal entries vanish. The six reciprocal pairs require at least six. Contradiction.

Three channels follow by column scaling in the [signed Pascal factorization](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md). The proof does not require all marks to be units or have the same valuation. It gives exact width three also for five or six taps as long as some chosen four have all six pair products surviving. In contrast with the [seven-unit Fano test](https://github.com/eliottcassidy2000/math/blob/675654227885489bc806ceb3e87009fe51fbd695/research/rh-witt-fano-pair-channel-characteristic-two-intrinsic.md), the residue picture is not initially visible: the two quartets must first be normalized separately, and the comparison itself must then pass the pole test. This is the marked-overlap mechanism, not a claim of global shtuka descent.
