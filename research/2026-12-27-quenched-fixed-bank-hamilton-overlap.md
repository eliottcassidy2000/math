# Quenched joint Hamilton overlaps: fixed banks and named triple marks

## Theorem

For a uniformly random labeled tournament T on n vertices, sample r
independent uniform Hamilton paths *of that very tournament*, with replacement.
Fix r>=2. Let K_ab be the number of common directed arcs of paths a,b.
Then

    E_T TV(Law((K_ab)_{a<b}|T), product_{a<b} Pois(2)) = O_r(1/n).

The same expected bound holds under H(T)^2 weighting. This is a joint
quenched result, not a pooled r-path experiment. In addition, for any chosen
three paths the chance of a common arc, conditional on T, is
4/n+O_p(n^(-3/2)); the chance of two or more is O_p(n^(-3/2)).
Conditional on exactly one common arc, its named identity approaches uniform
on the M actual tournament arcs in TV at rate O_p(n^(-1/2)).
Here O_p is with respect to the uniform tournament, or its H^2 tilt.

## Input: one nonnegative collision bank

Let N=n-1, M=n(n-1)/2, and for a subset B of actual arcs write
h_B=Pr(B subset of a uniform Hamilton path of T). For k>=0 put
m_k=C(N,k)/C(M,k), A_k=sum_{|B|=k}h_B^2, L_k=C(M,k)m_k^2,
V_k=sum_{|B|=k}(h_B-m_k)^2=A_k-L_k. Extend zero beyond N (where relevant).
Indeed sum h_B=C(N,k). In particular m_0=1,V_0=0.
For each fixed W>=1, under the H^2 tilt

    E D_W = O_W(1/n),   D_W=sum_{k>=0} W^k V_k.             (1)

This is precisely the collision-floor proof in [pass 1006](https://github.com/eliottcassidy2000/each-problem/blob/4feac075224c6598986ffc8bcb2fcea241986198/research-index/transfers/1006-s108-quenched-hamilton-overlap-poisson.md),
with arbitrary fixed radius W: E_tilt sum W^k A_k =
E_tilt(1+W)^K=e^(2W)(1+O_W(1/n)) by the two-order run expansion,
whereas L_k<=2^k/k! and sum W^k L_k=e^(2W)+O_W(1/n).
The latter follows from the explicit falling-factorial ratio and its
O(k^2/n) relative lower bound. This is the only random tournament input,
apart from the established Var(H/EH)=O(1/n) when transferring back to
unweighted T. No pooled r- or 2r-path result is needed.

## Disjoint-at-each-path marked tensor network

Use index e=ab for the unordered pairs of path labels. For each e choose
a set B_e of actual arcs of size j_e. At each path a require that the sets
B_ab (b!=a) be pairwise disjoint, and let k_a=sum_{b!=a}j_ab.
The joint binomial moment with this local disjointness requirement is

    D_j(T) = sum_{(B_e) locally disjoint} product_a h_{union_b B_ab}.

For each path a build the tensor T_a in the indices B_ab, with entry
h_union on locally disjoint tuples and zero otherwise. Write T_a=Q_a+E_a,
where Q has value m_{k_a} on disjoint tuples and zero otherwise.
These tensors satisfy exactly, for fixed incident subset sizes,

    ||Q_a||_F^2 = Multinomial(k_a; j_ab) L_{k_a},
    ||E_a||_F^2 = Multinomial(k_a; j_ab) V_{k_a}.

Thus D_j is the full graph contraction of these tensors over K_r.
Every single-E term in the expansion of the contraction is ZERO:
freeze the tuple of its incident disjoint subsets. The sum over all
remaining indices with other tensors Q is constant over all such tuples,
by arbitrary permutations of the M arc labels. The sum of E_a over its
incident tuple is zero, since every union of size k_a occurs with the same
multinomial multiplicity and sum(h_B-m_{k_a})=0. This argument retains
local disjointness at other vertices even when nonincident sets can overlap.

Weight coefficients by 2^(sum_e j_e), corresponding to the coefficient
l1 norm of the multivariate monomial product(z_e-1)^j_e. Equivalently
combine the lengths into the tensor indices, with each tensor entry
multiplied by 2^(k_a/2). Its squared Frobenius norm is therefore

    sum_k [2(r-1)]^k L_k <= exp(4(r-1))
and for its error tensor the same sum with V in place of L, namely
D_{2(r-1)}. The norm of a complete graph tensor contraction, with every
edge index shared exactly twice, is at most the product of the Frobenius
norms. To see this, merge two adjacent tensors by contracting ALL shared
indices (matrix multiplication after grouping axes, with Frobenius
submultiplicativity); repeat, with no internal edges left after any merge.
The absolute sum over lengths is bounded by this contraction estimate using
nonnegative tensors of absolute values or their fixed-length norms.

It follows that if D_W<=1 for W>=2(r-1), then

    sum_j 2^(sum j_e)|D_j(T)-D_j^0| <= C_r D_W,             (2)

where D^0 uses Q at every vertex. The reason the bound is linear, rather
than proportional to sqrt(D_W), is the exact vanishing of each one-error
term. All other terms contain at least two errors, with product of their
norms at most D_W on this good event.

Compare D_j^0 to independent Pois(2) binomial moments
P_j=product_e 2^j_e/j_e!. Let l=sum_e j_e. Ignoring all disjointness gives
at most product_e C(M,j_e) times product_a m_{k_a}.
Since m_k=(N)_k/(M)_k<= (2/n)^k, D_j^0<=P_j.
For a lower bound restrict to choices where ALL B_e are mutually disjoint,
giving (M)_l/product_e j_e! times product_a m_{k_a}.
The ratio to P_j is at least 1-O_r(l^2/n): use
(N)_k/N^k>=1-k(k-1)/(2N), (M)_l/M^l>=1-l(l-1)/(2M),
and (1-1/n)^l>=1-l/n. A negative lower bound is harmless when l is
large or a size exceeds the range. Therefore

    sum_j 2^(sum j_e)(P_j-D_j^0)=O_r(1/n).                 (3)

All series are absolutely summable by the product factorial denominators.

## Restoring real overlaps instead of merely disjoint selections

For an actual sample of r paths let an arc occur in d paths. Local
disjointness permits selected pair labels for this arc to form a matching
on those d path labels. Its contribution to the marked polynomial is

    f_d(z)=sum_{matchings J on these d paths} product_{e in J}(z_e-1).

For d=1 it is 1, for d=2 it is z_e, and for d>=3 its coefficient l1 norm
is at most C_r=sum_{matchings J of K_r}2^|J|.
Thus the signed polynomial with coefficient bank D_j differs from the
true overlap probability polynomial only on samples where some arc occurs
in >=3 paths. If L_* counts such arcs, their coefficient l1 distance is
at most E[(C_r^L_*+1)1_{L_*>0}|T] <= C'_r E[C_r^L_*-1|T].

For a specified triple u, let L_u count its common arcs.
Its binomial moments are sum h_B^3. Expanding around m_k yields

    sum_{|B|=k} h_B^3 <= m_k L_k + (3m_k+1)V_k,

as |h_B-m_k|<=1. For k>=1, m_k<=(2/n)^k. Consequently, for any fixed
R>=1,

    E[R^L_u-1|T] <= O_R(1/n) + 4 D_W   (W>=R-1).

Also L_*<=sum_u L_u. If b=C(r,3)>0, convexity of exp gives
C_r^(sum_u L_u) <= (1/b)sum_u C_r^(b L_u). Increase the fixed W to dominate
C_r^b-1 and 2(r-1). This bounds the signed-to-real coefficient error by
O_r(1/n+D_W). For r=2 this step is empty.

On D_W<=1, (2),(3), and coefficient inversion compare the real overlap
bank in TV to independent Poisson with error O_r(1/n+D_W). On D_W>1
use TV<=1. Equation (1) and Markov prove the result averaged under H^2.
Finally H/EH>=1/2 has complement of uniform probability O(1/n), and on
this event the H^2 tilt density is bounded below by a positive constant
since E H^2/(EH)^2=1+O(1/n). This transfers expected TV O_r(1/n) to uniform
tournaments. This proof is a deterministic tensor comparison conditional
on each T plus a single two-path moment bank; it also avoids a
square-root loss for the quenched statement.

## Named triple-common marks at the first rare scale

From (1), V_1,V_2=O_p(1/n). With m_1=2/n, cubic expansion gives
    sum h_e^3=M m_1^3+3m_1 V_1+O(V_1^(3/2))
             =4/n+O_p(n^(-3/2)).
For k=2, m_2=O(n^-2), L_2=O(1), and the same cubic expansion gives
    E[C(L_u,2)|T]=sum h_B^3=O_p(n^(-3/2)).
Hence E L_u minus Pr(L_u=1) is at most 2 E C(L_u,2), proving the
probability estimates in the theorem. Additionally
    sum_e |h_e^3-m_1^3|
       <=3m_1^2 sqrt(M V_1)+3m_1 V_1+V_1^(3/2)
       =O_p(n^(-3/2)).
The sum over named arcs of the discrepancy between their h_e^3 and
probability of being the unique triple-common arc is bounded by
E[L_u 1_{L_u>=2}|T]<=2 E C(L_u,2). Divide the resulting l1 estimate
by Pr(L_u=1)=4/n+O_p(n^(-3/2)), obtaining normalized TV O_p(n^-1/2)
from uniform actual arc labels.

This gives the first rare shared-three mark with its identity retained.
It does not yet compute the full signed 1/n correction to the joint
pair-overlap law (which also has repeated-vertex and path-order effects),
nor a quenched limit inside every score fiber. Fixed r is essential to
the displayed constants. The same marked contraction mechanism as the
[covering-depth factorial moments](https://github.com/eliottcassidy2000/math/blob/9fd58192a0524fc2cd22cd364c6228e4a65e38d3/01-canon/theorems/THM-406-covering-depth-master-object-factorial-moments-and-spectral-identity.md)
now retains the identity of the physical overlap instead of treating pair
counts as independent observations.
