# Exact Pell local-depth profiles for Erdős #367 and #935 are signed graph constraints

The [two-branch Pell height budget](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-pell-two-branch-exact-height-budget.md) tracks excess in the third member of three consecutive integers. The [published #935 lower construction](https://arxiv.org/html/2601.22401v3#S4.SS2) uses the rail N_j=8y_j², where (3+√8)^j=x_j+y_j√8; the first two sites N_j,N_j+1 are powerful. We classify exactly which prescribed prime valuations in N_j+2 coexist, compute the density of their Pell indices, and show that the resulting obstruction can contain any graph. This is not a solution of either all-start upper-bound problem.

## The signed graph and the exact index density

Write α=3+√8. For each selected odd prime p_i assume that the least h_i>0 with α^(h_i)=−1 modulo p_i exists and is odd; all congruences take place in the indicated quadratic algebra. Put w_i=v_(p_i)(α^(h_i)+1), and prescribe the exact target
```
v_(p_i)(N_j+2) = w_i+t_i,       t_i≥0.
```
By the known factorization and odd-prime lifting, precisely one branch 2j−σ_i, with σ_i∈{−1,+1}, must be divisible by d_i=h_i p_i^(t_i), and the valuation of that branch at p_i must be exactly t_i. Also p_i∤h_i. Form the two constraint sets:
```
gcd(d_i,d_l)>1       ⇒  σ_i=σ_l ;
v_(p_i)(d_l)>t_i     ⇒  σ_i≠σ_l .
```
Contract the equality edges. The remaining graph, with any resulting loops retained, must be bipartite. This condition is necessary and sufficient, including at exact first valuations (t_i=0).

For necessity, opposite branch indices are coprime, and any same-branch condition imposing too many copies of p_i overshoots its target. For sufficiency apply generalized CRT to 2j≡σ_i mod d_i. A valid signing gives one residue modulo D=lcm_i d_i. If v_(p_i)(D)>t_i, the signing sends a rule with that extra exponent to the opposite branch. This can occur in a valid signing only for t_i=0 (otherwise the same pair would also be joined by equality). The branch for i is then automatically nonzero modulo p_i. If v_(p_i)(D)=t_i, exactly one of p_i new lift digits makes its branch divisible by p_i^(t_i+1); exclude it. The lift digits at distinct p_i are independent CRT coordinates. Two distinct signings cannot give the same initial residue because all h_i>1 are odd. Thus the density in positive indices j is exactly
```
0                                                     if the graph is not bipartite;
(2^c/D) · product over i with v_(p_i)(D)=t_i of (1−1/p_i)  otherwise,
```
where c counts the connected components of the contracted graph, including isolated vertices. The formula concerns exact depth; if inequalities ≥ are substituted, the negative edges disappear and a same-branch assignment always works.

## Any finite simple graph occurs

Orient each edge e of a prescribed simple graph in either direction. Choose distinct odd primes s_v for vertices and u_e for edges in one interval (Y,2Y−2), with Y>30 sufficiently large. Let P_n be the Pell Lucas sequence with roots 1±√2. By the Bilu–Hanrot–Voutier primitive divisor theorem, every odd index used below has a primitive odd divisor. For a primitive divisor p of P_n at odd index n, α has order exactly 2n in the norm-one subgroup modulo p: the order of −α is n. Hence h_p=n and p≥2n−1, since this order divides p−1 or p+1. Distinct prescribed ranks have distinct primitive primes.

- For each vertex v introduce one base mark with rank s_v.
- For edge e directed v→w, first introduce a source prime p_e with rank s_v u_e. Then introduce the corresponding target mark with rank s_w p_e.
- Prescribe t_i=0 for every mark, regardless of w_i.

All source primes p_e are larger than the small primes s_v,u_e, and are pairwise distinct. None is another selected mark with a different rank; no base or target prime occurs as a factor in a rank. Therefore two rank moduli intersect precisely through the tag s_v of their vertex component. The source prime p_e occurs only in the rank of its target mark, inducing exactly one inequality edge between the v and w components. There are no unintended constraints. Choose a triangle to get a concrete existence result: three groups of exact valuation requirements are pairwise realizable (even when all requirements of the pair of groups are imposed), but there is no single Pell index realizing all three. The effect is about exact valuations, not the existence of simultaneous large squares without upper caps.

The primitive divisor reference is [Bilu, Hanrot, and Voutier, *Existence of primitive divisors of Lucas and Lehmer numbers*](https://oskar-bordeaux.fr/handle/20.500.12278/166397), with the odd Pell sequence a nondegenerate Lucas sequence. The exclusion of p=2 is automatic for its primitive divisors.

## Concrete handoff

Fixed-quota lower constructions can all use one branch, but an argument carrying *both lower and upper valuations* must preserve the signed component graph. Our test prices those exact constraints without searching the Pell orbit. It leaves the principal all-start difficulty open: controlling the exceptional initial depths and multiplicative abundance of marks.

Three earlier analogies: [guarded Zeckendorf allocations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) preserve a hidden divisibility carry, [Golay affine centroids](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) separate support architecture from point collisions, and [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) distinguishes a period skeleton from the extra local read. Here the skeleton is equality from shared phase divisors, while an overshoot veto is an inequality.


## Minimal powerful caps cost no lower-bound strength on a homogeneous bank

Take any bank of eligible primes in X<p≤2X, X a sufficiently large integer. The rank bound h_p≤(p+1)/2 gives h_p≤X for odd p≤2X. Consequently no selected prime divides the common rank modulus H=lcm h_p. All exact lift depths t_i can be prescribed together on one branch by taking 2j−1=H∏p_i^(t_i), not just on an unspecified later residue class. In particular take t_i=max(0,2−w_i). Then every selected prime has its **minimum available powerful valuation** max(2,w_i), and there are no unnecessary powers of selected primes in the index. This preserves every lower bound from the same eligible bank that previously multiplied the index by every p_i: those p_i with w_i≥2 can be omitted from the lift multiplier altogether. The gain in comparing the result with n²(log n)² is at least exp(2Σ_(w_i≥2) log p_i−2log H), up to an absolute constant on the Pell rail. Indeed the guaranteed third-site contribution is at least (∏p_i)², whereas log n is comparable to H∏_(w_i=1)p_i.

This does not promise the literal cap two at an exceptional prime with w_i>2: it already overshoots at the first admissible phase, and no member of that branch can reduce its valuation. The important distinction for lower bounds is that such exceptional primes supply credit rather than extra height cost. The argument does not bound their frequency.
