# Sharp codimension of a prescribed Gilbreath tie mask

Here the inputs are increasing real points, followed by their positive successive gaps. Later rows take adjacent absolute differences. A fixed mask records right wins, left wins, or ties. This is a theorem about selection languages, not about the frequencies of consecutive-prime patches.

## Exact ties: rank, not the tie count

Compile the mask as in the [guarded selection atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502). The gap starting at rank i is the form x_(i+1)-x_i. At each cell let a be right parent minus left parent in the compiled circuit. Store +a or -a as the child at a prescribed strict win, with sign chosen to make the value positive; at a prescribed tie add a as an equation and store the zero row as its child. Let A be the matrix of all compiled tie equations and r its rank over Q.

For any increasing P-point pool, at most binom(P,m-r) of its m-subsets realize the mask. Indeed, choose r independent rows and r pivot columns with invertible square submatrix B. Keep all nonpivot source ranks. Choosing their pool values in order leaves at most one solution for the pivot positions; that solution may fail ordering, signs, or pool membership. This extends the [one-tie endpoint injection](https://github.com/eliottcassidy2000/abstract-structures/commit/1d624b150ad240a9c0740869a3c8db389de46ddb).

If the mask is realizable over the reals, the exponent m-r is sharp even on the interval pool {1,...,P}. In fact its count on that pool is c P^(m-r)+o(P^(m-r)), with c>0. By induction down the triangle the exact realization set consists of Ax=0 and the strict signed comparison and order inequalities. In the cube 0<x_i<1 it is relatively open in ker A and nonempty: translate and positively dilate a realizing list, which preserves all signs. Its boundary lies in finitely many hyperplanes of lower dimension, since all strict inequalities admit a simultaneous strict point. The integer kernel is a full lattice in the rational kernel (e.g. clear denominators in a rational basis). The elementary lattice Riemann sum in a lattice basis therefore gives c as the relative volume normalized by that lattice. Allowing x_m=1 changes only a lower-dimensional face. In particular density decays as P^(-r) for every realizable mask with ties, on this explicit pool.

## Approximate ties: charge error after the zero reset

At strict cells require the prescribed actual sign, and at prescribed tie cells allow the actual absolute difference to be at most epsilon. Use the same compiled shadow, setting its tie outputs to zero. Give gaps error budgets e=0; give prescribed tie outputs budget e=1, and give a strict output the sum of its two parent budgets. Inductively each actual output differs from its shadow by at most epsilon times its budget. At a tie whose incoming budgets are e_L,e_R the compiled equation thus satisfies |a·x| <= epsilon(1+e_L+e_R). This accounts for upstream near-ties rather than pretending their actual values were zero.

Choose the same independent row/column block B. If t_s=1+e_L+e_R is the tolerance multiplier in selected tie row s, the allowed pivot coordinate j is in an interval of radius epsilon sum_s |(B^-1)_(js)| t_s given its nonpivots. On a pool with minimum gap d>0, a resulting uniform bound is

    binom(P,m-r) prod_j (1+floor(2 epsilon sum_s |(B^-1)_(js)| t_s / d)).

A different basis or pivot set can improve the factor. Fixed epsilon/d therefore preserves the power bound; no independence of the error intervals is assumed.

## Triangular numbers as the span of a sharp family

Take m>=4, let n=m-1, and prescribe first comparison row all right, all later comparisons tied. The n original gaps must be a,a+b,...,a+(n-1)b with a,b>0. The r=n-2=m-3 equations from the next comparison row are independent (vanishing second differences of gaps); the later tied rows add no rank. The source positions are x_i=x_0+ia+binom(i,2)b. Thus the triangular number T=binom(n,2) is exactly the span coefficient, not just a matching number. On {1,...,P} the exact count is sum over positive integers a,b of max(P-na-Tb,0), asymptotic to P^3/(6nT) by the two-variable Riemann sum on na+Tb<1 after rescaling. Direct subset enumeration matches all 42 pairs with m=4,5,6 and m<=P<=18; for P=18 the counts are 60,14,3 respectively.

The [marked integral lattice archive](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) also keeps Newton coordinates and distinguishes basis-visible information from joint rank. Here the exact count depends on the whole tie row span; for approximate ties the inverse pivot geometry matters too. Neither result prescribes what a consecutive-prime sieve selects or controls the anchored prime-3 wall.
