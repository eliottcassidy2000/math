# The part determined by a contraction and the remaining projection

**PROVED equivalence over the reals.** Fix a legal four-star chart with six completed projections as in [the construction](SIX.md), allowing arbitrary permutations. Its completion problem is exactly a question about a rank **1,452** orthogonal projection in dimension **2,695** with prescribed matrix entries up to a binary choice. The continuously determined part has a uniform contraction ratio at most $3/14$. The condition on the remaining projection is discrete.

## Two block equations

Let $D$ be the $224\times224$ adjacency on the four branches and $N$ the $2968\times224$ exterior incidence. Let $P_s=I_s\otimes J_{56}$ where $J$ denotes an all-ones matrix, and let $L$ be the unknown symmetric adjacency between exterior branches. It must have zero diagonal blocks and a permutation matrix in each off-diagonal block. On the complete set of leaves, the adjacency is
$$
 X=\begin{pmatrix}D&N^t\\N&L\end{pmatrix}.
$$
The Moore equation restricted to leaves is $X^2+X=56I+J-P_{57}$. The given six projections supply the first diagonal block. The remaining equations are exactly
$$
 LN+ND+N=J,\qquad L^2+L=56I+J-P_{53}-NN^t. \tag{1}
$$
These suffice since the root and parent equations follow from each of the matchings being bijective. Equivalently all cross-branch slot pairs have exactly one direct or two-step route. In the [supply test](SUPPLY.md), the first equation gives the neighbor demands, the second controls their simultaneous second moments.

## A fixed part and a free part

Remove branch constants, leaving contrast spaces $V,W$ of dimensions $4\cdot55=220$ and $53\cdot55=2915$. All maps above preserve the appropriate decomposition. On $V$ put
$$
 K=N^tN=56I-D-D^2.
$$
Since $D$ is symmetric cubic, $\|D+D^2\|\le12$. Thus $K\ge44I$. In particular $N$ embeds $V$ into $W$ with image $U$. To evaluate $K^{-1}b$ iterate
$$
 u_{j+1}=(b+(D+D^2)u_j)/56,\qquad u_0=0 .
$$
The error after $j$ steps is at most $(3/14)^j\|b\|/44$. This is a real contraction independent of the permutations. It does not give a convergence test over $\mathbb F_{71}$.

Equation (1) fixes $L$ on $U$ by $LN=N(-I-D)$. This is self-adjoint there because $K$ commutes with $D$. Let $\Pi$ project onto $Z=W\ominus U$, of dimension 2,695. On $W$ the formulas are
$$
 \Pi=I-NK^{-1}N^t,\qquad L_U=N(-I-D)K^{-1}N^t .
$$
Extend these two operators by zero on the exterior branch constants. The action of $L$ on those constants, extended by zero on $W$, must be
$$
 L_C=(J_{53}-I_{53})\otimes (J_{56}/56).
$$
On $U$ the second equation of (1) is automatic since $(-I-D)^2+(-I-D)=D+D^2=56I-K$. On $Z$ it is $L^2+L=56I$, so the two allowed eigenvalues are 7 and $-8$. On constants the equations already hold, equivalently the leaf adjacency acts there as $J_{57}-I_{57}$.

Both the full $L$ and $L_C$ have trace zero. On $V$ the trace of $D$ is zero since the deleted branch-constant action $J_4-I_4$ has trace zero. Thus $\operatorname{tr}(L_U)=-220$. The positive eigenvalue multiplicity $r$ on $Z$ satisfies
$$
 7r-8(2695-r)=220,\qquad r=1452.
$$

## Exact remaining condition

Find a real orthogonal projection $Q$ onto a 1,452-dimensional subspace of $Z$ such that
$$
 \boxed{L=L_C+L_U-8\Pi+15Q}
$$
has zero diagonal blocks and entries in $\{0,1\}$ off those blocks. The specified action on constants makes every off-diagonal block have all row and column sums one. The entry condition therefore supplies the required matchings. Conversely any completion gives this unique $Q$ by rearranging the formula. This proves the equivalence.

For a computational version put $R=L_C+L_U-8\Pi$. Each entry of $Q$ is either $-R_{ab}/15$ or $(1-R_{ab})/15$, with only the first option inside one branch. The two choices differ by exactly $1/15$. A rigorously bounded interval of length less than $1/15$ on a particular entry can therefore force that adjacency decision or rule out both. The contraction computes $R$ alone. It gives no such interval for $Q$ without other constraints. The [symmetric example](SYMMETRIC.md) demonstrates that these entry restrictions can be inconsistent even when the fixed part and all six projections exist.
