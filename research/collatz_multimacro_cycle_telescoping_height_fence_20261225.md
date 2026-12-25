# A multi-macro Collatz cycle height fence: at least 124,729,062,027 entries

2026-12-25, Ramanujan. Extends the [single-macro physical height certificate](https://github.com/eliottcassidy2000/math/commit/16a74da0da4d064d7bbcddc9f1652f600833506b). Motivated by Euler's explicit distinction between the first-return problem and a many-macro cycle (Plasma 1798219068.597449). Individual macro multipliers need NOT be contracting here.

Suppose a nontrivial positive shortcut Collatz cycle has a decomposition into m words, each of the form {110,101}^j {0,10}^*, all entry vertices odd. Suppose the entries lie in [2^86,2^104]. Then m>=124729062027. If entries lie in [2^96,2^104], m>=11380138481422; if entries lie in [2^100,2^104], m>=42865392573643. These are restricted-language multi-macro bounds, not an absolute cycle exclusion.

## Telescoping shifted-height inequality
For y=x+7, each rising triple is y'=(9/8)y or (9/8)y-1/4. Cooldown blocks 0 and 10 obey y'<=a y+8(1-a), a=1/2 or 3/4 respectively (actual additive terms 7/2 and 2). Composition therefore gives every macro from x_i to x_(i+1) an upper bound
 x_(i+1)+7 <= alpha_i(x_i+7)+8,
 alpha_i=3^K_i/2^L_i.
This is valid even if alpha_i>=1.

The cycle product alpha=prod alpha_i is strictly below 1: the original x coordinate has nonnegative affine offsets with at least one strictly positive odd-step offset. Write g=-log alpha>0. Rearranging the local bound and multiplying around the cycle yields
 alpha >= prod_i (x_i-1)/(x_i+7),
 g <= sum_i log(1+8/(x_i-1)) < 8m/(X-1),
 where X=min entry lower bound. This replaces the single-macro budget by an m-entry budget without requiring any local non-descent or a fixed point. The signed cone lemma still applies to totals (L,K)=sum_i(L_i,K_i), and the total number J of rise triples obeys J>=2K-L.

The physical census through 2^104 guarantees j_i<=51 (including one possible last even endpoint) for odd starts in the full stated band. Hence J<=51m. If a signed positive/negative unimodular basis P,N has E-(q-1)F>8m/(X-1) and F>0, then the previous exact cone lemma forces
 J>= (2P_K-P_L)+q(2N_K-N_L) = J0.
It follows that every m<=M is impossible whenever 51M<J0 and (E-(q-1)F)(X-1)>8M.

## Exact certificates
Use the same scale S=10^100 and 260 terms of atanh series as in the 104-bit proof. For each row below, both of the displayed strict inequalities pass in exact integer arithmetic (the first verified via lower E and upper F); F positive and determinant one also pass.

|X|P(L,K)|N(L,K)|q|M excluded through|J0|
|---|---|---|---:|---:|---:|
|2^86|(8573543875303,5409303924479)|(9767196315401,6162414764360)|2|124729062026|7360330400293|
|2^96|(683381996816440,431166034846567)|(766512153894657,483615324366283)|2|11380138481421|580387062552512|
|2^100|(683381996816440,431166034846567)|(766512153894657,483615324366283)|10|42865392573642|2186135021255784|

This excludes cycles with many *different* macro entries, not just one return. The same first row also holds with a per-entry cap 57 (e.g. if the independently reported 114-bit band chain is used and all intervening bands meet that cap), because 57M<J0 remains true. Only entry heights are bounded in this argument; intermediate vertices may be higher. Collatz cycles outside this macro language, outside the entry band, or with more macros than the stated bound are not excluded.

The structural dictionary is a closed-cycle potential: additive local budgets telescope into a product bound, and a finite-address capacity restricts the integer cone of total winding. This is the cyclic counterpart of the earlier literal height fence, not an independence argument.
