# Sharp universal apex-mean banks for the 55 and 34 wings

For n≥4, an equal-weight multiset of signed contact masks x∈{−1,1}^n reproduces the uniform one-apex Hamilton mean on **every** labeled n-vertex tournament if and only if

    E x_i is the same for every i,    E x_i x_j=0 for i≠j.

The common first moment need not be zero. In particular the shortest banks for the Fibonacci wings n=55 and n=34 have sizes **56 and 36**, respectively, improving the common 64-mask bank.

## Necessity as well as sufficiency

The [cut-and-charge formula](hadamard_marked_apex_cut_charge_contact_degree_20261212.md) in signed coordinates has linear term (1/2)Σ l_i x_i and quadratic term −(1/2)Σ w_ij x_i x_j, with Σ l_i=0. Converse negates the charges and preserves the pair weights. Testing T and its converse separately isolates the two moment requirements. All permutations of a transitive spine have a nonconstant charge vector with sum zero; subtracting a pair of such tests differing by a swap forces any two first moments equal.

For the second moments m_ij use the transitive cut weights in every permutation. A double subtraction (I−(ab))(I−(cd)) for four distinct labels leaves a scalar multiple of the rectangle e_ac−e_bc−e_ad+e_bd. This scalar is nonzero somewhere: the first four transitive positions have w_12=w_23=w_34=1, w_14=2, giving a nonzero rectangle on a=1,b=3,c=2,d=4. Hence all rectangle differences of m vanish by relabeling. This implies m_ij=u_i+u_j (take m_ij−m_ik independent of i outside j,k, and absorb a common constant). Its dot product with w is now the weighted-degree dot product Σ d_i u_i. The transitive weighted degrees are nonconstant for n≥4, so permuting and subtracting two degree tests forces u to be constant. The weight total is positive, so that constant vanishes. This proves the asserted criterion. The reverse implication is the signed-coordinate formula itself.

## Optimal bank sizes

With B masks as rows, the columns are n pairwise orthogonal sign vectors in R^B, so B≥n. When there are at least three columns, B is divisible by four: multiply every row by the first column and compare the now balanced second and third columns, which are orthogonal. Each of their four joint sign patterns occurs equally often. For the two targeted sizes this already gives B≥56 or B≥36.

Both lower bounds attain. A symmetric Paley conference matrix of order q+1, for q=13 or 17, is formed from the quadratic-character difference table over F_q by bordering with a first row and column of ones (corner 0). Character orthogonality gives C C^T=qI and its diagonal is zero. The block matrix

    [[C+I, C−I], [C−I, −C−I]]

has sign entries and orthogonal rows; its orders are 28 and 36. Tensor the order-28 matrix with [[1,1],[1,−1]] to get order 56. Normalize the first column to all ones and discard it. The remaining columns have zero means and pairwise zero products; take 55 or 34 of them. Thus the two relevant wings admit exact optimal mean banks without approximating any Hamilton count.

These are exact one-apex mean readers, not required to reproduce distributions or named seam outcomes. In particular no claim is made that compressing the mean this way improves the pointwise Chan–Pak selector.
