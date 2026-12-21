# Reciprocal crown edits add coherently, not by their number

In the [reciprocal unit-border calculation](https://github.com/eliottcassidy2000/math/blob/23aec4c222922262d52d84436e0d6c3f208d1d31/research/euler-gilbreath-crown-reciprocal-unit-border.md), fix m≥3, K≥4, r=mK and D=mK(K+1)/2−K². Choose one mixed inventory a. For each pure inventory p_i, add an integer weight w_i to both cells (a,p_i) and (p_i,a), and put s=Σ_i w_i. For Boolean toggles w_i is 0, +1 on a forbidden cell or −1 on an allowed cell. Then:

* If s=0, the nonzero Smith factors remain 1^(r−1),D.
* If s≠0, they are 1^(r−1), g, s²/g, where g=gcd(D,|s|).

For example, at m=3,K=8, take a=(7,1,0). Adding the two forbidden reciprocal pairs gives s=2, hence 23 unit factors followed by 2,2. Adding one forbidden pair and removing the allowed pair instead gives s=0 and preserves the original list with 44. A single reciprocal pair remains the cheapest unit repair, but a larger edit bank can reintroduce ambiguity.

## Proof

Make the integral symmetric decomposition C⊕0 as in the reciprocal calculation. The mixed axis is primitive, and after an integral shear the edited block is C bordered by u=Σ_i w_i u_i, where u_i represents e_(p_i). The solution of Sx=e_(p_i) in the marginal coordinates of the linked proof has x_(p_j)=1/D for every j, not just j=i. Thus u_i^T C^(-1)u_j=1/D for all i,j.

Also C^(-1)(u_i−u_1) is integral. Indeed, subtracting the marginal solutions cancels the 1/D terms, and all remaining marginal coordinates are integers in the saturated marginal image. Therefore u=s u_1+Cz for an integral z. The symmetric shear subtracting z from the border replaces u by s u_1. Its new diagonal is still zero: all differences u_i−u_1 pair to zero against all pure marks and against one another under C^(-1). This proves the s=0 assertion and gives determinant ±s² if s≠0.

Reduce C to diag(1,…,1,D) by separate integral row and column basis changes. Both transformed tail coordinates of u_1 are units modulo D: the old one-dimensional kernel at each prime divisor of D has pure mark λ≠0 by the marginal calculation. Eliminate the r−1 unit pivots. The resulting 2×2 block has top-left D, off-diagonal entries s times integers coprime to D, and bottom-right an integral multiple of s². Its entry gcd is g and its determinant has magnitude s², giving the stated factors.

More generally, take k mixed axes that project to part of an integral basis of the free complement (for instance, a collection with a unitriangular marginal-kernel readout). For arbitrary pure–mixed weight matrix W, with no mixed–mixed edits, the same shears replace each border by its own signed column sum s_j times u_1, without changing the zero mixed corner. A unimodular change on the mixed axes sends (s_1,…,s_k) to (gcd_j |s_j|,0,…,0). Thus many independent marked axes can add at most one rational dimension through pure coupling alone. This differs from the independent mixed–mixed matrix insertion and depends on the rank-one pairing of all pure marks.

This is a finite integer support calculation, not a claim of occurrence among consecutive primes.
