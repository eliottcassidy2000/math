# Sparse cyclic BCH encoders through distance twelve

[Euler's planted-progression Newton selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796860968504709?thread_ts=1796855245.499679) and the [distance-five/six replay](slack_seminar_five_six_sparse_bch_4_to_20_20261210.md) extend to the following **32 exact witnesses**.
- Distance pair 7/8: extension degrees 7 and 9–20.
- Distance pair 9/10: every extension degree 10–20.
- Distance pair 11/12: every extension degree 13–20.

For each pair 2t+1 / 2t+2 and listed degree s, the cyclic code has length 2^s−1 and dimension 2^s−1−ts; the extended version adds one parity slot at the same dimension. The number of inputs touching any output is at most the respective distance. This is a finite result at BCH parameters, not a claim of unrestricted length optimality.

For example in degree 13 (polynomial bitmask 0x201b), the distance-eleven taps are {0,159,318,477,636,795,2556,3065,6203,6254,6630}. The parity multiplier 1+X^159 leaves twelve taps.

## Search and proof

For step a coprime to n, plant 0,a,…,ta. The missing t field labels must supply the negatives of the planted odd power sums p₁,p₃,…,p_(2t−1); signs disappear in characteristic two. Fill in even ones via p_(2j)=p_j². The odd Newton identities become t linear equations in the t unknown elementary coefficients. Solve when nonsingular and require their monic degree-t polynomial to divide X^(2^s)−X, checked by repeated squaring in its quotient. Roots are then distinct and in the field. When the reconstructed labels satisfy these equations, Newton identities inductively give the specified odd powers, while squaring gives the even powers. Discard repeated or zero labels and replay the entire cyclic root set.

The [replay](../../04-computation/slack_seminar_sparse_bch_distance_8_10_12_20261210.cjs) independently checks field primitivity, shift coprimality, and exact zeros (the Frobenius orbits of α¹,α³,…,α^(2t−1)) for each witness. They include the consecutive powers 1 through 2t, giving the lower bound 2t+1 by Vandermonde. The witness itself gives equality. As in the prior rung, the first n−ts shifts form a basis; each probe has the promised input bound.

The parity multiplier adds just the root 1 and gives 2t+2 taps after canceling the progression. Its shifts generate the even subcode. Omit any 2t+1 chosen shifts: projection of the relation space onto those slots is surjective, because its relation Evaluation columns have exponents 0 and the odd exponents up to 2t−1; by squaring, any short binary dependence would have all Vandermonde checks 0 through 2t. Assign distinct omissions to the 2t+1 original odd taps by Hall (each has 2t+2 eligible shifts). Select a basis of remaining even shifts and add the odd word with parity 1. This preserves the local arity 2t+2 and gives exact distance 2t+2.

