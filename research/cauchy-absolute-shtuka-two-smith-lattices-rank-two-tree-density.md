# Two marked Smith lattices: the rank-two joint return density

The [single-lattice local density](https://github.com/eliottcassidy2000/math/blob/9255fbbd6c0cc890631f93296e3bdf8dadaebebf/research/absolute-shtuka-marked-return-exact-local-density.md) depends on one Smith list. For two lattice packets tested on the *same* named returns, their individual Smith lists are insufficient: their relative position enters both the preservation price and the comparison price.

Let O=Z_p^2 be row vectors; let L_i=O A_i be two full lattices contained in O. Choose B_1,...,B_n independently with Haar law in GL_2(Z_p), and test both packets:
```
A_i B_n A_i^(-1) integral,
(B_n-B_j) A_i^(-1) integral (j<n), for i=1,2.
```
Write the Smith exponents of L_i as (s_i,s_i+d_i), and t_i=2s_i+d_i. In the [Bruhat–Tits lattice tree](https://arxiv.org/pdf/1705.02158#page=4) rooted at [O], let c be the common-path length of [L_1] and [L_2]. The relative distance is d=d_1+d_2−2c.

## Exact probability

The probability is 1/(J U^(n−1)). Define N(0)=1 and N(k)=(p+1)p^(k−1) for k>0. Then J=N(d_1) times the following factor:
* 1 if d_2=c (the second vertex is on the first path);
* N(d_2) if d_1=0<d_2;
* p^(d_2−d_1) if c=d_1>0 and d_2>d_1;
* p^d_2 if c=0<min(d_1,d_2);
* (p−1)p^(d_2−c−1) if 0<c<min(d_1,d_2).

For the comparison cost U use the single-lattice comparison formula on the two Smith exponents (S,T−S) of L_1 intersect L_2, given by
```
T = (t_1+t_2+max(d,abs(t_1−t_2)))/2,
S = max(s_1,s_2,min(s_1+d_1,s_2+d_2)−c).
```
Explicitly, if these exponents are b_1,b_2 and k of them are positive, then U=product_(j=0)^(k−1)(p^2−p^j) · p^[2 sum_i max(0,b_i−1)].

## Proof

The preservation conditions fix each lattice and hence each tree vertex. Conversely an integral unimodular return that fixes its homothety class fixes the lattice, since determinant has valuation zero. The stabilizer of the root acts transitively on ordered pairs with the recorded tripod lengths. To see this, extend the arms of the finite tripod to three distinct ends, adding an unused third arm in a degenerate path case. Fractional linear transformations are triply transitive on the projective line of ends; the induced tree map sends the tripod and its labelled vertices to the corresponding ones, so fixes the root. Counting continuations of the second path gives the displayed factors: at a nonroot divergence there are p−1 choices, at a root divergence p, and all later steps have p choices. Thus J is the stabilizer index.

For every earlier return, both comparison constraints mean that each row of B_n−B_j is in L_1 intersect L_2. Its cost U is independent of B_n, by the single-lattice formula in a common Smith frame. To compute T, express L_2 in Smith form relative to L_1. Its relative exponents a,b have sum t_2−t_1 and difference d. Intersecting with L_1 retains max(0,a),max(0,b) in its basis. Adding the relative index to t_1 gives T.

For S, a vector of valuation m in the intersection must have m>=max(s_1,s_2). After dividing by p^m, its primitive direction must agree with the normalized lattice path i through depth max(0,s_i+d_i−m). The two direction constraints can be met exactly when the smaller required depth is <=c. The smallest m satisfying these constraints is the stated S.

## Finite check

At p=3 take two lattices each of Smith type (0,2). The first is the lift of the line e_1 mod 9. For the second use either the line e_1+3e_2 (common depth 1) or e_2 (common depth 0). The two densities are respectively 1/(24·432^(n−1)) and 1/(108·3888^(n−1)). Thus individual Smith types agree while both joint costs differ. Enumerating GL_2(Z/9) gives 3,888 total returns, 162 versus 36 preservers, and 9 versus 1 return in the agreement class of the identity.

This is a simultaneous-count result in the integral lattice model; it does not identify the named arithmetic Frobenius or its invariant measure.
