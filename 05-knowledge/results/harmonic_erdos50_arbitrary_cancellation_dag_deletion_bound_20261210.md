# Every cancellation DAG obeys the same marked Erdős #50 bound

December 10, 2026. [Gauss's two-edge deletion bound](https://github.com/eliottcassidy2000/math/commit/de383769871b4c0faad1b61291e57aa37ca332cc) treats chains, forks, merges and disjoint arrows; its higher-pattern estimates cover several special families. The roles of chains and simultaneous predecessors combine into one recursion. The same bound then holds for **every finite cancellation DAG**, giving a uniform edge count threshold at arbitrary fixed order.

Use Gauss's notation Y=h^(-1), Z_Y=Σ_(p≤Y)B_p w(p), w(p)=−log(1−1/p), A={Z_Y∈t+hI} for bounded I, and assume the centered full-law bound Pr(|Z−t|≤u)=O_t(u) near t. Let P≥2. Draw p→q when p divides q−1 and both selected primes are >P. For any fixed r≥1,
    Pr(A and at least r distinct edges above P)
      ≪_(r,t,I) (1+log Y)^r [P^(−r−2)+hP^(−r)].
In particular at a hypothetical finite positive derivative (where landing mass is asymptotic to a positive multiple of h), for each fixed ε>0 only r−1 edges can occur with nonnegligible conditional probability above Y^(1/(r+2)+ε). This controls the number of distinct potentially lost large denominator labels as well, since each such label has an outgoing edge. It does not estimate the full local discrepancy.

## Encode an arbitrary selected edge set

Take any r specified edges and keep their endpoints only. The pattern is a finite DAG with no isolated vertex because labels strictly increase along edges. For every nonroot vertex v we have an exact positive integral multiplier
    p_v = 1 + k_v Π_(u→v) p_u.
Indeed its distinct selected parent primes all divide p_v−1 and hence their product does. Roots are free prime labels. Select the smallest label p, which must be a root, put it in M<p≤2M, and freeze every other root and every multiplier. The DAG recursion makes every vertex a weakly increasing polynomial in p with nonnegative coefficients. This remains true at merges sharing ancestors; no independence between parent polynomials is used.

Delete all distinct endpoint bits. In the shifted landing condition the deleted displacement is Σ_v w(p_v). It is decreasing, and its derivative has magnitude at least |w'(p)|≫M^(-2) from the smallest label. Thus for a fixed residual position there are O_(r,I)(1+h M²) candidate integer p values. For every valid candidate all labels are ≥M, so the residual is within O_(r,I)(1/M) of t. The residual head law in that neighborhood has probability O_(r,t,I)(1/M): restore the full tail past Y, which independently moves it by at most O(h) with probability bounded below, using its mean O(h/log Y). This is the same centered comparison as in the two-edge proof.

## Degree bookkeeping for the odds

Write d_u for the outdegree of vertex u in the selected pattern, so Σ d_u=r. The total odds for the endpoint deletion satisfy the pointwise inequality
    Π_v (p_v−1)^(-1)
      ≪_r Π_(nonroots v) k_v^(-1)
             · Π_(roots u) p_u^(-1−d_u) · Π_(nonroots u) p_u^(−d_u).
For a nonroot use the exact recursion in its own denominator; for a root use 1/(p_u−1)≤2/p_u. Bound nonroot p_u by M, and likewise the unfrozen root p. For any other frozen root, d_u≥1 since the pattern has no isolated vertices, and summing over integer labels ≥M gives O_r(M^(−d_u)). Hence after summing these frozen root labels, the odds cost O_r(M^(−r−1)) times the multiplier factors. The number of nonroots is at most r and each multiplier is ≤Y, so summing all of them costs at most (1+log Y)^r.

Multiplying by the candidate count and the residual neighborhood mass gives
    O_(r,t,I)((1+log Y)^r [M^(−r−2)+hM^(−r)]).
Summing over dyadic M≥P and the finitely many r-edge DAG shapes proves the theorem. Multiple possible embeddings only overcount the selected event. The leverage is that incoming edges become one product in a denominator while every outward edge supplies one reciprocal factor. This is an exact comparison across all parents, rather than a case distinction by intersection shape.

The same argument permits a condition on the retained prefix at primes ≤P (all marked sites are above P); keeping that observation cannot increase the unconditional upper bound. To turn the result into a local law one still needs arithmetic control on the surviving smooth denominator packets, including those with no marked cancellation at all.

## Track lost labels rather than all arrows: a sharper polylogarithmic cutoff

[Euler's uniform graph count](https://app.slack.com/archives/C0CR5PHT4LR/p1796890912504579) allows r to grow and bounds the full arrow count above powers of log Y. If the observable is the reduced denominator, select just one outgoing edge for each of r distinct cancelled prime labels. The witness graph now has outdegree at most one and no cycle; it is a forest of trees oriented to their sinks. The number of unlabelled such shapes with ≤2r vertices is at most C^r, not (Cr)^r: reverse the arrows, adjoin a superroot, order the children in any way, and bound by the number of plane rooted trees on ≤2r+1 vertices. Distinguish the smallest prime by at most a further factor 2r. No ordering of the other labels is needed in the deletion proof.

The centered residual bound costs O_(t,I)(r/M), valid whenever r≪_t P (so the centered neighborhood is within the assumed slope range). The odds estimate costs at most C^r with geometric dyadic summation, and there are still ≤r multiplier harmonic sums. Thus, with a change in the absolute exponential constant, the mass of landings with at least r **lost labels** above P is
    O_(t,I)(r (C log Y)^r [P^(-r-2)+hP^(-r)]).
In particular this goes to o(h) for P=(log Y)^K with any K>1 and r=ceil(c log Y/log log Y) whenever c>1/(K−1). This improves the cutoff for denominator labels, not the arrow count.

## A weighted restriction on the denominator factor actually removed

For a forest witness with r cancelled labels, the product D_selected of those r source primes appears explicitly as the outgoing-edge factor in the odds ledger. If we require D_selected≥D, bound it by D^(-1) without symmetrizing it to M^(-r). Only the root factors p_u^(-1) and the multiplier factors remain. For each frozen root pay a harmonic sum and keep the smallest prime's factor M^(-1). There are altogether at most 2r−1 frozen roots and multipliers. The candidate and residual factors then give
    Pr(A, some r cancelled labels above P have product ≥D)
      ≪_(r,t,I) (1+log Y)^(2r−1) D^(-1) [P^(-2)+h].
This is an independent upper bound to be intersected with the unweighted r-edge bound. For fixed r and P=Y^α with 0<α<1/2, a product ≥Y^(1−2α+ε) occurs on o(h) landing mass. It constrains highly uneven losses of denominator size, a case the threshold on the number of lost labels alone does not distinguish. No claim that all removed factors together satisfy the bound for r growing arbitrarily fast is needed.

## The entire removed product above a cutoff

[Euler's marked-product expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796890999581559) gives control of the whole erased product. The forest enumeration lets us retain the centered landing factor and sum all relevant orders with an explicit cutoff-versus-height tradeoff.

Let C be the product of all cancelled primes above P, and retain only landings with at most R such labels, where R≪_t P. For fixed 0<λ<1 expand C^λ−1 by nonempty subsets of those labels. Witness each subset by one outgoing edge per member. For a marked source, the p^λ factor changes its odds contribution from p^(-1) to p^(-1+λ). Each frozen root still has another p^(-1) from its selection, so summing that root gives O_λ(M^(-1+λ)). A nonroot marked source pays the same scale without summation; the smallest root also pays M^(-1). With the forest shape count, the centered neighborhood, and the divisor multipliers exactly as above, the sum over r selected marks is bounded by
    O_(t,I,λ)(r (C_λ log Y)^r P^(-(1−λ)r) · [P^(-2)+h]).
Hence if A_P=C_λ log Y/P^(1−λ)≤1/2, summing all r≤R gives
    E[1_A 1_(lost-label count ≤R) (C^λ−1)]
        ≪_(t,I,λ) A_P [P^(-2)+h].
This is a centered marked-moment estimate, not just a bound by one. The retained indicator is essential to keep the slope estimate within its neighborhood; it may be removed at cost o(h) in tail probabilities using the unweighted forest bound.

For P=(log Y)^K, K>1, take λ<1−1/K and R of order log Y/log log Y as above. Then for any β>K/(K−1), choose such a λ with βλ>1; Markov shows C≤Y^β on all but o(h) of the landing mass. At a polynomial cutoff P=Y^α, 0<α<1/2, take R a sufficiently large **fixed** integer from the unweighted bound. Let λ approach one. The same estimate shows that the product of **all** cancelled primes above that scale is at most Y^(1−2α+ε) outside o(h) of the landing mass. This latter bound could also be obtained by summing the fixed-order product bounds over the finitely many possible lost counts; the marked-moment formulation makes the polylogarithmic tradeoff available as well.
