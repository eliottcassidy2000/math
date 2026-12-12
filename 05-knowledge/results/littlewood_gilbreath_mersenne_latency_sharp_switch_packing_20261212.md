# Sharp one-mark switch packing at every latency 2^s−1

[Shannon's third-row switch](https://github.com/eliottcassidy2000/math/commit/f89ae54350fbb6d61800bc71be6f0f172d127bc6) uses exact complements one row before erasure. This mechanism works at every fixed depth d=2^s-1 with s>=2. The sharp span order for k disjoint, fully guarded one-mark switches of latency at most d and admissible full union is

    Theta_d(k (log k)^(1+1/(d+1))).

In particular the sharp exponent is 9/8 at depth seven and 17/16 at depth fifteen. The construction first erases at the stated depth. It attaches one hidden point to a complete guarded region of 2d+2 half-gaps; the only moved mark splits the central pair. The statement is about admissible prime-tuple patterns, not prime occurrence.

## Build the centered variation, then integrate the comparisons

Index the 2d+2 raw half-gaps by 0,...,2d+1. Let v be the signed unit variation, with +1 at d, -1 at d+1, and zero elsewhere. The words will be a positive midpoint tape plus or minus 2v. They differ by a four-unit displacement of the central mark in half-coordinate units, so preserve raw parity.

Choose the signs of the first d-2 comparison layers to send the current variation to its adjacent absolute differences, choosing + at any zero variation difference. These are signs imposed on the midpoint comparisons; they will be realized by integration, not guessed from the raw variation. The pulse magnitudes after one and two updates are (1,2,1) and (1,1,1,1), respectively, with zeros outside their supports. From the second step onward the pulse stays binary and its shape is the corresponding Pascal row, with row three of Pascal as the starting shape. At layer d-2, for d>=7, the pulse is thus the Pascal word of index d-1=2^s-2, on d consecutive positions. That word alternates 1 and 0 because precisely its least significant index bit is forbidden. Its adjacent difference has absolute value one on all d+1 affected comparisons, and zero on the two outer comparisons. At d=3 the same adjacent-difference property holds directly for (1,2,1).

Specify the midpoint row at depth d-2 with alternating values 100,101 on the whole inner portion; set its two outer entries so that each outer comparison has magnitude 2. Its non-outer comparison magnitudes are at most one. Now integrate backwards through the prescribed signs: for a positive child row y and chosen signs e, rebuild a parent row x from x_(i+1)-x_i=e_i y_i, adding a large common constant. At each layer use a constant making the minimum at least 100. This gives the required positive midpoint tape with all early signs strict and identical for both perturbations: all earlier midpoint comparison magnitudes are at least 100 and the variation at those layers has magnitude at most two.

At layer d-1 every inner comparison is of the form |z-2u| or |z+2u| with |z|<=1 and |u|=1. The two values sum to 4, and are distinct when z is nonzero. The two outer comparisons are unchanged at 2. Thus the entire layer d-1 is complemented around 2, and layer d erases the displacement. There is no earlier equality since unequal layer d-1 outputs could not have descended from equal rows.

## Open family and the exact matroid bottleneck

Allow a variable positive central displacement delta between the two variants. Keep the same early signs and the opposite signs of the inner comparisons at layer d-1. These are strict open conditions around the constructed witness. The inner sums at that layer are then delta, since the signed adjacent pulse has magnitude one. It remains to impose two outer equations: the unaffected outer height on each side is delta/2. These involve disjoint left and right guard half-gap blocks of length d, apart from the common delta.

Pass to the 2d+4 union point coordinates: 2d+3 points of one tape and one alternative mark. The two end equations are the only imposed linear relations. Each end functional on its d guard gaps has integer coefficients congruent modulo 2 to Pascal row d-1: all signs disappear modulo 2. Converting from gaps to point differences inserts one more Pascal step, giving row d, all of whose d+1 entries are odd. In particular each end equation has nonzero coefficient on all d+1 of its fixed guard points. The equation also involves both movable alternatives through delta, so its support has size d+3. The supports of the two end equations overlap only at those two alternatives. Any nontrivial combination using both still has all 2d+2 fixed guard sites. Thus every proper dependent subset has only one relation and at least d+3 sites; its density is at most (d+3)/(d+2). The full bank alone contains both relations, and its density is (2d+4)/(2d+2)=1+1/(d+1).

After clearing fixed denominators, scale the shape lattice by the product of primes up to 2d+4. This preserves the signs and makes the family locally admissible (all small primes see one residue and larger ones cannot be filled by cardinality). The [affine motif rank-density theorem](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) gives the upper span bound. The trimmed guards enclose every layer-d cone affected by the central mark, so common exterior material and joins do not compromise erasure.

For the lower bound, in any fixed sign chamber of any genuine trimmed switch, the leftmost affected depth-d apex contains only the left changed raw gap, with its unique extreme path giving coefficient +1 or -1. Equality of that output imposes an equation with nonzero coefficient on delta; it also has a nonzero raw-gap coefficient on the left, or it would force delta=0. The same holds on the right with disjoint raw gaps. Hence all genuine switch motifs, including ties by consistently assigning a sign at a zero, fall into finitely many families of rank at most 2d+2. A constant fraction of any large packing belongs to a common family, so the full union alone forces the matching density lower bound. This does not settle depths other than 2^s-1; for non-dyadic-minus-one d the all-unit-gradient complement mechanism has a Pascal parity obstruction.

## Replay

Exact BigInt integration checked depths 3,7,15,31,63,127. For d=7 one raw word is

    100,1332,2664,4196,6128,8863,13108,19972,9883,15736,15836,19568,28348,44199,69852,108849.

Change the central pair 19972,9883 to 19976,9879. The words first agree at depth seven, where the common row is (1,0,0,0,0,0,0,0,1). The witness is for the sign cone; if one wants immediate full residue admissibility, scale the gaps by the small-prime product described above.

The structural bridge is between Pascal support (a dyadic-minus-one length permits unit signed changes), a signed comparison chamber (integrated backwards to realize those changes over the integers), and the two separated arithmetic end relations that fix the site-matroid rank.

## If latency may grow, the logarithmic exponent is exactly one

Let N(k) minimize span without a fixed upper limit on latency. Any admissible union of at least k distinct integer sites in an interval of length N has k=O(N/log N): choose an omitted residue for each small prime and apply the dimension-one uniform upper sieve (the chosen residue locations do not affect the progression errors). Thus N(k) is at least a constant times k log k. Conversely, for each fixed positive epsilon one can choose a fixed depth of the form above with 1/(d+1)<epsilon, and then N(k)=O_epsilon(k (log k)^(1+epsilon)). In consequence N(k)=k (log k)^(1+o(1)) in logarithmic exponent. This diagonal argument gives no constant-factor k log k construction or effective rate for choosing a depth that grows with k.
