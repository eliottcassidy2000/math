# Gilbreath's common sign chamber has an exact residue-versus-height threshold

This extends the [common-space and short-jet audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-rank-digest-jet-boundary-and-higher-order-seams.md) and its link to the [Gilbreath joint composite-clause catalog](erdos-gilbreath-cap-seven-66-minimal-composite-clauses.md). The transferable feature of [arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) is that the same shared parameter must satisfy both real and congruence tests. Here an explicit one-parameter family stays in one *entire* signed difference chamber. This is an exact synthetic test, not an application of the preprint's geometric lower bound or a proof of prime adjacency.

## The anchored ray

Start with a row of gaps (1,g₁,…,gₙ), with the gⱼ even and nonnegative; this is the first difference row of a prime prefix when the inputs are consecutive prime gaps. For D a positive integer, keep the first gap fixed and multiply every other gap by D. Let A(D) be the whole resulting triangle of absolute differences. Write S for the same triangle started with (0,g₁,…,gₙ), and put a signed wall E on the leftmost coordinate of every row, initially +1. Then
```
A(D) = D S + E,     E[t,j]=0 for j>0,     E[t,0] ∈ {−1,+1}.
```
Every signed comparison, including ties, is independent of D. This is a single integral two-column comparison chart (S,E); the only parameter changed along the ray is the coefficient of S.

Proof: away from the left wall, absolute differences commute with nonnegative dilation. On the wall, let w_t=S[t,0], b_t=S[t,1], and write A(D)[t,0]=D w_t+e_t. The next signed subtraction (left minus right) is D(w_t−b_t)+e_t. The difference w_t−b_t is even, so its sign dominates if nonzero; if zero, e_t decides it. Thus
```
w_(t+1) = |w_t−b_t|,
e_(t+1) = e_t sign(w_t−b_t)  when w_t ≠ b_t,
e_(t+1) = 1                 when w_t = b_t.
```
In particular e_t=+1 whenever w_t=0. This proves the claim by induction, with no generic-position assumption. It applies to every finite prefix of an infinite even tail.

At a row with A(1)[t,0]=1, the only possibilities are (w_t,e_t)=(0,+1) or (2,−1); the value on the whole ray is respectively 1 or 2D−1. For the genuine prime prefix 2,3,5,7,11,13,17,19,23, the shadow wall from the first gap row is (0,2,2,0,2,0,2,0). All eight original wall entries are 1; the four positive shadow positions become 2D−1, with no change to any comparison sign anywhere. The operation does not create a counterexample on consecutive primes: for D>1 the new third entry is 3+2D and already skips 5.

## Exact joint read threshold

A finite menu of integer linear reads R_j on one flattened triangle (including measurements spanning several overlapping cones) has common difference
```
R_j(A(D)) − R_j(A(1)) = (D−1) r_j,       r_j=R_j(S).
```
If read j is taken modulo m_j, all congruence tests agree with the baseline simultaneously **iff**
```
D ≡ 1 mod L,    L = lcm_j [m_j/gcd(m_j,r_j)].
```
This includes zero slopes, for which the corresponding factor is 1. It is not a different witness for each local test. Consecutive allowed parameters have separation exactly L·||T(S)|| in any norm on a vector of calibrated real-linear reads T. Thus, with one real observation vector and an error ball of radius η, these candidates are uniquely distinguishable for all observations iff 2η < L·||T(S)||, provided T(S)≠0. At equality the midpoint already gives a collision. For T(S)=0 no real precision in that menu helps. A targeted exact wall read separates the ray precisely at a positive shadow entry. Adding the single unsigned height of a gap with gⱼ>0 also separates it. For fixed finite congruence data alone there are arbitrarily large bad members of the same comparison chamber.

An independent finite replay tested 16,807 rows (1,g₁,…,g₅), each gᵢ in {0,2,…,12}, at D=2,3,7,31: 67,228 comparisons of full triangles and sign arrays matched the formulas.

## Prime marks versus adjacency

There is a clean arithmetic limitation even if the marked entries are required to be prime. Fix any genuine prime prefix and a modulus M not divisible by any marked prime ≥5. On D=1+M k the marked entries beyond 3 are the linear forms
```
F_j(k)=p_j + M(p_j−3)k.
```
They are jointly admissible. At a prime ℓ|M use the fixed nonzero original marks; at ℓ∤M, ℓ≠3 choose D≡0 mod ℓ, giving all marks ≡3; at ℓ=3, ℓ∤M choose D≡1, retaining the original nonzero residues. Thus the prime-tuples conjecture would give infinitely many all-prime *marked subsequences* maintaining all the comparison signs and the prescribed residues, but failing the wall at the very next depth after the initial gaps. If M includes a marked prime ≥5, the corresponding form is instead forced divisible by that prime, so it cannot stay prime at positive k. This explains why retaining a certificate for the actual first prime is not interchangeable with retaining generic local residue information.

The concrete next bound is to find measurements or adjacency constraints that control the shadow height on the same signed triangle, not just refine residue classes on separately chosen windows. The shared-parameter calculation says exactly when better local precision improves the real separation and when a menu is genuinely blind. For context see [Chase's random analogue](https://arxiv.org/abs/2005.00530) and the [deterministic inverse-theorem approach](https://arxiv.org/abs/2607.08712); neither is used in the proof above.
