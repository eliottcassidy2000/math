# Integral depth-one translation: exact Smith factors for separated directions

[Heraclitus's Project 11 calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad09771ad85d56c94f7f4e41248beab9b8236dad/research/heraclitus-depth-one-witt-translation-exact-rank.md) gives the depth-one rank below the characteristic cutoff. The integral polynomial model has an all-cutoff refinement: exact p-adic Smith factors, including the cost of repeated translations at distinct depths in each independent direction. It is a comparison for the ordinary integral polynomial model, not a claim that higher Witt digits are ordinary translations or that the global Frobenius data glue.

Let L be the lattice of polynomials of total degree <N over Z_p in m variables. Choose independent coordinate directions from a Z_p basis. In direction i, let there be a_i translation differences, with integer steps t_(i,j)≠0. Assume **within each direction** that either all the steps are units, or all are divisible by p. Put s_i=sum_j v_p(t_(i,j)), and a=sum_i a_i. The nonzero Smith valuations of their product are exactly the multiset
```
sum_i [s_i + v_p(e_i!/(e_i−a_i)!)]
  over e_i≥a_i and sum_i e_i<N.
```
All other source directions are killed after invertible basis changes. For example, for the second difference of step 2 on degree <7 at p=2, the surviving labels e=2,3,4,5,6 give valuations 3,3,4,4,3. Below N≤p and for unit shifts the surviving factors are all units, recovering the characteristic-p rank in the source-compatible range.

## The two integral normal forms

For unit integer steps in one direction, Δ_t=(T_1−I)U_t(T_1) where U_t(1)=t, also for negative t by using inverse translation. As translation is unipotent on a finite degree bank, U_t(T_1) is triangular with unit diagonal and is invertible integrally. Strip these commuting invertible factors. In the monic falling-factorial basis X(X−1)...(X−e+1), Δ_1 lowers the label by one with coefficient e. Its repeated difference therefore has coefficient e!/(e−a_i)!.

For a step t divisible by p, use ordinary differentiation D on the same finite degree bank:
```
Δ_t = t D · V_t(D),    V_t(D)=sum_(j≥0) t^j D^j/(j+1)! .
```
The sum terminates. All coefficients are integral, since v_p((j+1)!)≤j, and the constant term is 1, so this factor is invertible. Strip it. In the monomial basis D lowers the label by one with coefficient e. Thus use a falling-factorial basis for unit directions and a monomial basis for divisible directions; tensor these monic bases in the total-degree truncation. Nonzero output labels are distinct. After permuting rows and columns the operator is diagonal with the displayed factors, which proves the Smith list.

## Why mixing depths in one direction needs another comparison

For mixed depths in a single direction, stripping the same units reduces the operator to p^s Δ_1^u D^v, not p^s times one repeated lowering operator in a common integral basis. Already on degree <4 at p=2, take Δ_1 Δ_2. On x² and x³ the output columns in basis (1,x) are (4,0) and (18,12). Their Smith factors are 2 and 24, with valuations 1,3. Merely adding shift depths to the falling-factorial diagonal would give valuations 2,2. The total determinant agrees and the individual lattice losses do not. This is an integral incarnation of the distinction in Project 11: the rational lowering rank cannot replace the named integral carry record.
