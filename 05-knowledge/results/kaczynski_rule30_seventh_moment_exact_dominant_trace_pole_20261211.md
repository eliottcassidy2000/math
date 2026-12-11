# Moment seven has one dominant positive missing-trace pole

2026-12-11. [Euler isolated a positive order-seven pole](https://app.slack.com/archives/C0CR5PHT4LR/p1796982032004199), proving the eighth-moment onset of Fibonacci alternation is sharp. The full order-seven leading term can be identified. For the depth-two Rule 30 transfer at width n,

    ordered seventh collision trace - histogram trace
      = 14 rho^n + O((23/2)^n),

where rho≈11.6103099133065 is the reciprocal of the unique small positive root specified below. In particular the leading correction has **positive sign at both width parities**.

## Combine the constant and marked branches before locating roots

For each partition lambda of 7 other than (7), its Schur contribution is weighted by the symmetric-group dimension f^lambda. Euler's exterior-square argument kills mixed targets containing 1. The all-1 word contributes O(phi^(5n)). The complete remaining 0/2 branch, including all-2, is the trace of the nth power of

    S_lambda(B_0)+S_lambda(B_2).

For lambda of height at least three, B_0 has rank two and its Schur image vanishes. Only B_2 with nonzero eigenvalues 1,sqrt(2),-sqrt(2) remains; a nonzero tableau of height three uses 1 at least once, so its eigenvalue magnitude is at most (sqrt(2))^6=8.

For the three two-row shapes lambda=(7-j,j), j=1,2,3, use Euler's two-dimensional gap matrices C_ell and set

    H_j(z)=sum_(ell>=0) z^(ell+1) det(C_ell)^j Sym^(7-2j)(C_ell).

The complete 0/2 transfer polynomial is

    P_j(z)=det(I-z S_lambda(B_2)) det(I-H_j(z)).             (1)

This is the matrix determinant lemma, factoring S_lambda(B_0) through the rank-two underlying space. It also follows by adding the constant and marked log derivatives. **The denominators of the marked renewal cancel before locating eigenvalues**, so they are not additional contributions.

## Exact root-count certificate

To reproduce (1), insert for odd ell=2m+1 the matrix [[0,t],[t,t-1]], t=2^m; for positive even ell=2m+2 insert [[2t,2t],[0,t-1]], t=2^m. Expand each gap Schur coefficient as a polynomial in t, then sum each monomial over m using 1/(1-2^a z²) and its z² or z³ prefactor. The ell=0 term is zero for j>=1. For the constant determinant use semistandard tableaux of shape (7-j,j) on the labels with eigenvalues 1,sqrt(2),-sqrt(2), each monomial u supplying a factor 1-z u. Exact multiplication and division give these ascending coefficient lists:

```text
P_1 = [1,0,-1026,0,486545,-5460,-141794418,4356128,28485613227,-1581536856,-4194445045942,347766287680,469944187695539,-52016817708564,-41054003913230710,5636052479120032,2843035220479766032,-460075723547543104,-157835733851859705184,29055253926348191744,7076728572061392571648,-1446154787906123837440,-257371377804167504316416,57449282289748684177408,7606286533811366412206080,-1835066716727613910941696,-182572682123025688397611008,47238383458789716538687488,3549070716829304627706986496,-977127876984811076194402304,-55581173780771899091045056512,16116017779729677187171745792,695727874798362700456960983040,-209463529572639169342263525376,-6884546004694293305965471072256,2114642356202708742114742632448,53065027168274096394006618439680,-16331538836337776284403459162112,-312310321009409138074260414136320,95162283519469696933753685803008,1365278084540283903085938516951040,-413348459094209675949960165588992,-4257958376053683275405081582764032,1313473038328800051455833619300352,8893013133817691422080085641920512,-2892648952903855746323078314983424,-11122145743068728076725358759510016,3793007997649277720609054043144192,6460349110596203326522610218434560,-1981270977739384343658414647279616,-607489968785730237902049574387712,68523907765507906531225971458048,4512678299457487783343213772800,-125650913987466097902261108736,-2475880078570760549798248448]
P_2 = [1,-6,-788,4776,282030,-1731748,-60981176,380386736,8936538129,-56786379926,-943566267700,6127114828200,74457896443456,-496024620778176,-4492955720821760,30867127848381952,210222115385860096,-1500189875952201728,-7680710433664909312,57521240993894236160,219295203925317124096,-1749556492298887364608,-4862405205666727723008,42276792485330194268160,82391820757224933818368,-809748726084002132262912,-1031131177579200301236224,12216169339192375496409088,8795176620751303456325632,-143594663471389350941425664,-38163388630236163710386176,1293582510450406186148691968,-135995497377831605252390912,-8718234410835638765423165440,3522283238675449768115699712,42419483262257748491089477632,-27099740422694044247248601088,-140908035715525225744366043136,114787978427440309078006431744,289322358911058067767074750464,-268967443932970753508960632832,-293333893097555143300772528128,277934227662718333041038589952,54385341384093515367919386624,-8917036845477504792632754176,-372349152441305785809502208,19342813113834066795298816]
P_3 = [1,0,-432,0,78975,-320,-8143696,-13568,530533312,8142848,-23108122624,-641056768,692556300288,20641480704,-14433488207872,-243189940224,208121830047744,-2059235491840,-2028715051581440,88386131984384,12703761642291200,-925994949017600,-45906672043950080,3857086790238208,72497398689038336,-4644337115725824,-562949953421312]
```

For P(z)=sum p_i z^i of degree D, apply the [Schur–Cohn inertia test](https://www.cambridge.org/core/journals/proceedings-of-the-edinburgh-mathematical-society/article/schurcohn-theorem-for-matrix-polynomials/5AB9F1B5788EC10C3C510CB2218B26FE) to the reversed polynomial with descending coefficients a_i=p_i 2^i 23^(D-i). A root w satisfies P(2/(23w))=0. Form the symmetric matrix

    H[i,j] = sum_(t=0)^min(i,j) (a_(i-t)a_(j-t) - a_(D-i+t)a_(D-j+t)),
       0<=i,j<D.

Exact fraction-free elimination, updating each trailing entry by (h_ij*h_kk-h_ik*h_kj)/previous_pivot, gives the following signs for the diagonal congruence pivots:

    j=1 : 54 positive, 0 negative, no zero
    j=2 : 45 positive, 1 negative (last), no zero
    j=3 : 26 positive, 0 negative, no zero.

Thus exactly one eigenvalue exceeds 23/2 in modulus, counted with multiplicity. Direct homogeneous integer substitution in P_2 gives + at z=43/500 and - at z=431/5000, both below 2/23. The unique root in the disk is real, positive and simple; bisection gives .086130345138669. Its trace sector has multiplicity f^(5,2)=C(7,2)-C(7,1)=14. All remaining eigenvalues have modulus below 23/2, which proves the asymptotic. This is a finite-seam calculation, not a theorem on individual Rule 30 orbits.

Archive prompts: [four-vertex tournament trace census](https://github.com/eliottcassidy2000/math/blob/933acccbf6d585d1077526f6eebe72df2109dc18/01-canon/theorems/THM-4823-the-four-4-vertex-tournaments-census-by-scores-and-one-trace-pattern-free-classes-and-w4-free-equals-locally-transitive-plus-a-sink-tail.md) suggested retaining the trace beyond score statistics; [rational signed-response audit](https://github.com/eliottcassidy2000/math/blob/f85273b9287501163634b71fff3f737361cb4e32/session198/rational-response-coverage/audit/rational-replay/AUDIT.md) suggested checking the decisive signs exactly; [primitive trinomial state periods](https://github.com/eliottcassidy2000/math/blob/44965214bc03b97fb994074216a3c7f110875b31/05-knowledge/results/slack_seminar_three_sparse_lfsr_probe_codes_20261209.cjs) suggested distinguishing an actual return spectrum from its normalization denominator.
