# A single marked element whose entire Smith clock first separates at fourth order

The [cubic-phase example](https://github.com/eliottcassidy2000/math/blob/5830ae470d693f3e81c0bae6e00235601d5ca18b/research/marked-smith-clock-third-order-cubic-phase.md) keeps the mean and variance at every power. There are also two reduced integral orders with the same monogenic rational marking for which the first **three** centered moments agree at every prime and every power, while the fourth differs. The construction uses a congruence order to make the weighted cyclic lattices into actual rings without demanding that either cyclic lattice is itself multiplicatively closed.

## The two four-cycle lattices

Fix a prime p, let K=Q[u]/(u⁴−p²⁰), and R=Z[u] inside K. For w=(w₁,w₂,w₃,w₄) nonnegative with sum 20, let L_w have basis
```
1, p^(−w₁)u, p^(−w₁−w₂)u², p^(−w₁−w₂−w₃)u³.
```
It is an R-module: multiplication by u is the cyclic shift with weights p^w_i. Use offsets from 5 given by
```
(0,5,0,−5)   and   (3,4,−3,−4).
```
At power k, the Smith offsets from 5k are the sums of k mod 4 consecutive offsets. Both lists have mean zero. The second moment at residues 1 and 3 is **25/2** in each case, and at residue 2 it is **25** in each case. All third moments vanish by opposite pairing. At residue 1 the fourth moments are 625/2 and 337/2, so the difference is 144; residue 3 has the same difference by complements. At residue 2 the offset lists are (5,5,−5,−5) and (7,1,−7,−1), giving difference −576. At residue 0 both lists are zero. This is the four-phase analogue of recovering a fourth cumulant after lower moments match in the [three-exit Heron clock](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/research/hardy_gilbreath_brownian_exit_heron_defect_and_fourth_cumulant_20261214.md); the models are otherwise distinct.

## A reduced, rationally monogenic ring realizing each clock

Put M=20 and I_w=p^M L_w. Then p^M R⊂I_w⊂R and I_w is an ideal of R, since each L_w is an R-module. Set
```
O_w={(a,a+b): a∈R, b∈I_w} ⊂ K×K.
α=(u, (1+p^M)u).
```
These are full-rank reduced integral orders, and α belongs to each. It generates K×K over Q: u and (1+p^M)u have coprime minimal polynomials X⁴−p²⁰ and X⁴−(1+p^M)⁴p²⁰, so this is the rational Chinese remainder presentation for their product. Away from p the two orders agree after localization.

Write c=1+p^M. In (a,b) coordinates, multiplication by α^k has first output u^k a and second output u^k((c^k−1)a+c^k b). Over Z_p the integral, invertible change of source variable b'=b+c^(−k)(c^k−1)a clears the off-diagonal block: the added term belongs to I_w because c^k−1 is divisible by p^M. The factor c^k in the second output is a unit. Thus the Smith multiset at p is exactly the union of the common R-clock and the chosen L_w-clock. All its means are 5k, since both four-by-four blocks have determinant valuation 20k. The first three moments coincide (the common summand cannot change the difference), and the full eight-value fourth-moment differences by k mod 4 are
```
0, 72, −288, 72.
```
At multiples of 4 the full clocks coincide. In the logarithm of the exponential-average comparison, the first differences therefore have coefficients 0, 3, −12, 3 at order t⁴, where t=τ log(p)/k as in the cubic example. At q≠p the local orders and mark agree exactly. This construction is a marked-order obstruction, not a calculation for Project 11's particular quotient.
